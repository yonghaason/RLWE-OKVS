#include "Dense_tests.h"
#include "rlwe-okvs/okvs.h"
#include "rlwe-okvs/sspmt.h"

#include "seal/util/uintarithsmallmod.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void requireDense(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

rlweOkvs::sspmtParams fixtureParams(const oc::CLP& cmd) {
    rlweOkvs::sspmtParams params;
    params.initialize(1 << 20);
    params.overflowLayers = 0;  // these checks drive the interval-budget sequencer
    if (cmd.isSet("he_nn")) {
        const auto degreeLog = cmd.get<int>("he_nn");
        requireDense(degreeLog == 13 || degreeLog == 14, "he_nn must be 13 or 14");
        params.heNumSlots = 1U << degreeLog;
    }
    if (cmd.isSet("flood_bits")) {
        const auto bits = cmd.get<int>("flood_bits");
        requireDense(bits >= 0 && bits <= 120, "flood_bits must be between 0 and 120");
        params.floodBits = static_cast<uint32_t>(bits);
    }
    params.heReturnModuli = cmd.getOr("return_moduli", params.heReturnModuli);
    params.heFloodModuli = cmd.getOr("flood_moduli", params.heFloodModuli);
    if (cmd.isSet("coeff_bits")) {
        const auto argument = cmd.get<std::string>("coeff_bits");
        std::istringstream input(argument);
        std::string token;
        std::vector<int> bits;
        while (std::getline(input, token, ',')) {
            requireDense(!token.empty() &&
                             token.find_first_not_of("0123456789") == std::string::npos,
                         "coeff_bits must be comma-separated bit sizes");
            const auto value = std::stoul(token);
            requireDense(value >= 2 && value <= 60,
                         "coefficient bit sizes must be between 2 and 60");
            bits.push_back(static_cast<int>(value));
        }
        requireDense(bits.size() >= 3 && argument.back() != ',',
                     "coeff_bits needs at least three primes");
        params.heCoeffModulus = std::move(bits);
    }
    return params;
}

// Distinct query keys with deliberately colliding slots and boundary starts.
// Query selection evaluates the session row map directly; the reference
// inner products below obtain the coefficients and starts from PrimeFieldOkvs.
std::vector<oc::block> queriesAtStarts(const std::vector<uint32_t>& targets,
                                     uint32_t range, oc::PRNG& rng) {
    std::map<uint32_t, std::vector<oc::block>> found;
    std::map<uint32_t, size_t> required;
    for (const auto target : targets) ++required[target];
    size_t remaining = targets.size();
    for (size_t attempt = 0; remaining && attempt < size_t(range) * 200; ++attempt) {
        const auto key = rng.get<oc::block>();
        const auto start = rlweOkvs::PrimeFieldOkvs::sessionStart(key, oc::ZeroBlock, range);
        const auto want = required.find(start);
        if (want == required.end() || found[start].size() == want->second) continue;
        found[start].push_back(key);
        --remaining;
    }
    requireDense(!remaining, "could not construct dense decode boundary queries");
    std::vector<oc::block> queries;
    for (const auto target : targets) {
        queries.push_back(found[target].back());
        found[target].pop_back();
    }
    return queries;
}

} // namespace

namespace rlweOkvs {

// This friend exercises the production preprocess/rotation/decode path without
// requiring the arbitrary test vector p to be the result of an OKVS encoding.
struct DenseDecodeTestAccess {
    static void check(sspmtParams params, uint32_t width, uint32_t inputPairs,
                      uint32_t span) {
        constexpr uint32_t queryCount = 16;
        // Small query geometry exercises routing boundaries with the selected
        // HE parameters against independently computed plaintext inner products.
        // Flooding stays enabled at its configured width.
        params.bandWidth = width;
        params.bandExpansion = double(inputPairs * params.heNumSlots) / queryCount;
        params.span_blocks = span;
        params.layerBudget = queryCount;

        SspmtSender sender;
        sender.init(queryCount, queryCount, params, oc::block(1123, width));
        const auto freshContext = sender.mContext->first_context_data();
        const auto returnContext = sender.mContext->get_context_data(sender.mReturnParms);
        requireDense(sender.mContext->parameters_set() &&
                         freshContext->qualifiers().sec_level == seal::sec_level_type::tc128,
                     "dense HE parameters did not pass the SEAL tc128 check");
        requireDense(sender.mContext->key_context_data()->parms().coeff_modulus().size() ==
                         params.heCoeffModulus.size() &&
                         freshContext->parms().coeff_modulus().size() + 1 ==
                             params.heCoeffModulus.size() &&
                         returnContext->parms().coeff_modulus().size() == params.heReturnModuli,
                     "key, fresh or returned prime count differs from the configured chain");
        for (const auto& q : sender.mContext->key_context_data()->parms().coeff_modulus()) {
            requireDense(q.value() != sender.mModulus.value(),
                         "plaintext prime overlaps the coefficient modulus");
        }
        requireDense(sender.mM == inputPairs * params.heNumSlots,
                     "unexpected dense HE fixture size");
        const auto range = sender.mM - width + 1;
        const auto blocks = sender.mNumBlocks;
        const uint32_t chunkBoundaryStart = blocks > 128 ? 127 : blocks + 1;
        const std::vector<uint32_t> targets{
            0, 0, 1, 1, blocks - 1, blocks - 1, blocks, blocks,
            range - 1, range - 1, range - 2, range - 2,
            range / 2, range / 2, chunkBoundaryStart, chunkBoundaryStart};
        oc::PRNG rng(oc::block(0x13528f6, uint64_t(width) * 100 + inputPairs));
        const auto queries = queriesAtStarts(targets, range, rng);

        seal::KeyGenerator keygen(*sender.mContext);
        const auto secretKey = keygen.secret_key();
        seal::PublicKey publicKey;
        keygen.create_public_key(publicKey);
        keygen.create_galois_keys(std::vector<int>{1, 0}, sender.mGaloisKeys);
        sender.mEncryptor = std::make_unique<seal::Encryptor>(*sender.mContext, publicKey);
        sender.mEncryptor->set_secret_key(secretKey);
        seal::Decryptor decryptor(*sender.mContext, secretKey);
        sender.buildFloodedMasks();

        std::vector<uint64_t> original(sender.mM);
        for (auto& value : original) value = rng.get<uint64_t>() % sender.mModulus.value();

        // Independent direct inner products in the original, unspaced vector.
        PrimeFieldOkvs okvs;
        okvs.init(queryCount, sender.mM, width, sender.mModulus);
        std::vector<uint64_t> coefficients(size_t(queryCount) * width);
        std::vector<uint32_t> starts(queryCount);
        okvs.setRowMapSeed(oc::ZeroBlock);
        okvs.generate_band(queries, coefficients, starts, oc::ZeroBlock);
        requireDense(starts == targets, "fixture query starts do not match targets");
        std::vector<uint64_t> expected(queryCount, 0);
        bool multiwrap = false;
        for (uint32_t item = 0; item < queryCount; ++item) {
            for (uint32_t d = 0; d < width; ++d) {
                expected[item] = static_cast<uint64_t>(
                    (static_cast<unsigned __int128>(coefficients[size_t(item) * width + d]) *
                     original[starts[item] + d] + expected[item]) % sender.mModulus.value());
                multiwrap |= (starts[item] % blocks + d) / blocks > 1;
            }
        }

        std::vector<std::vector<seal::Ciphertext>> inputs(sender.mNumBatch);
        std::vector<uint64_t> packed(sender.mNumSlots);
        seal::Plaintext plaintext;
        for (uint32_t pair = 0; pair < sender.mNumBatch; ++pair) {
            for (uint32_t row = 0; row < 2; ++row)
                for (uint32_t slot = 0; slot < sender.mRowSlots; ++slot)
                    packed[row * sender.mRowSlots + slot] =
                        original[slot * blocks + 2 * pair + row];
            sender.mBatchEncoder->encode(packed, plaintext);
            inputs[pair].resize(1);
            sender.mEncryptor->encrypt_symmetric(plaintext, inputs[pair][0]);
        }

        sender.preprocess(queries);
        sender.prepareRotations(inputs);
        if (params.decodeMode == DecodeMode::OutputWrap) {
            requireDense(sender.mRowRotations == 0,
                         "output wrap unexpectedly rotated an input ciphertext");
            for (const auto& input : inputs)
                requireDense(input.size() == 1,
                             "output wrap unexpectedly prepared rotated input copies");
        }
        std::vector<seal::Ciphertext> outputs;
        sender.encrypted_decode(inputs, outputs, 0, sender.mNumLayers);
        requireDense(outputs.size() == sender.mNumLayers, "dense decode dropped padding pairs");
        requireDense(sender.mNumRealLayers < sender.mNumLayers,
                     "fixture must contain padding pairs");

        // Recover the computation ciphertext from the production result by
        // cancelling the mask/flood ciphertext, switched down to the return
        // level like the output. When the sender floods above the return
        // level the two switches round separately, so the difference carries
        // one extra rounding term; it is a diagnostic, not an exact value.
        // No unmasked ciphertext is transmitted by this local fixture.
        int minimumPreFloodBudget = std::numeric_limits<int>::max();
        for (uint32_t pair = 0; pair < sender.mNumRealLayers; ++pair) {
            requireDense(sender.mFloodedMasks[pair].parms_id() == sender.mFloodParms &&
                             sender.mFloodedMasks[pair].correction_factor() ==
                                 sender.mFloodCorrectionFactor,
                         "mask is not at the flooding level");
            auto mask = sender.mFloodedMasks[pair];
            if (sender.mFloodParms != sender.mReturnParms)
                sender.mEvaluator->mod_switch_to_inplace(mask, sender.mReturnParms);
            requireDense(outputs[pair].correction_factor() == mask.correction_factor(),
                         "mask addition would rebalance the computation correction factor");
            auto computation = outputs[pair];
            sender.mEvaluator->sub_inplace(computation, mask);
            minimumPreFloodBudget = std::min(minimumPreFloodBudget,
                decryptor.invariant_noise_budget(computation));
        }
        requireDense(minimumPreFloodBudget > 0,
                     "dense HE computation exhausted its noise budget before flooding");

        std::array<uint32_t, 2> occupiedRows{};
        uint64_t emptySlots = 0;
        int minimumNoiseBudget = std::numeric_limits<int>::max();
        std::vector<uint64_t> decoded, packedDecoded, packedCoeffs;
        std::string packedOutput;
        seal::Plaintext packedPlain;
        for (uint32_t pair = 0; pair < outputs.size(); ++pair) {
            requireDense(outputs[pair].parms_id() == sender.mReturnParms,
                         "output did not reach the planned return level");
            requireDense(outputs[pair].correction_factor() == sender.mReturnCorrectionFactor,
                         "real and padding output correction factors differ");
            const int budget = decryptor.invariant_noise_budget(outputs[pair]);
            minimumNoiseBudget = std::min(minimumNoiseBudget, budget);
            requireDense(budget > 0, "dense HE fixture exhausted its noise budget");
            decryptor.decrypt(outputs[pair], plaintext);
            sender.mBatchEncoder->decode(plaintext, decoded);
            // The transmitted form: rescaled to 72 bits by the sender and
            // decrypted by the receiver's codec. It must give the same slots.
            packedOutput.clear();
            sender.mReturnCodec.pack(outputs[pair], packedOutput);
            requireDense(packedOutput.size() == sender.mReturnCodec.bytesPerCiphertext(),
                         "unexpected size of a packed output");
            sender.mReturnCodec.decrypt(packedOutput.data(), secretKey.data().data(), packedCoeffs);
            packedPlain.parms_id() = seal::parms_id_zero;
            packedPlain.resize(sender.mNumSlots);
            std::copy_n(packedCoeffs.data(), sender.mNumSlots, packedPlain.data());
            sender.mBatchEncoder->decode(packedPlain, packedDecoded);
            requireDense(packedDecoded == decoded,
                         "packed output decrypts to a different plaintext");
            for (uint32_t slot = 0; slot < sender.mNumSlots; ++slot) {
                const size_t physical = size_t(pair) * sender.mNumSlots + slot;
                const uint32_t item = sender.mSlotToItem[physical];
                const auto actual = seal::util::sub_uint_mod(
                    decoded[slot], sender.mMasks[physical], sender.mModulus);
                const auto want = item == UINT32_MAX ? uint64_t(0) : expected[item];
                requireDense(actual == want,
                    "dense HE mismatch: w=" + std::to_string(width) +
                    " pair=" + std::to_string(pair) + " slot=" + std::to_string(slot));
                if (item == UINT32_MAX) ++emptySlots;
                else ++occupiedRows[slot / sender.mRowSlots];
            }
        }
        requireDense(occupiedRows[0] && occupiedRows[1], "fixture missed one BGV output row");
        requireDense(occupiedRows[0] + occupiedRows[1] == queryCount,
                     "dense layout lost or repeated a query");
        requireDense(emptySlots, "fixture missed empty output slots");
        requireDense(width <= 2 * blocks || multiwrap, "fixture missed repeated wrapping");
        std::cout << "DENSE_HE_CASE mode="
                  << (params.decodeMode == DecodeMode::OutputWrap ? "output_wrap" : "output_swap")
                  << " N=" << params.heNumSlots
                  << " fresh_moduli=" << sender.mContext->first_context_data()->parms().coeff_modulus().size()
                  << " return_moduli=" << sender.mContext->get_context_data(sender.mReturnParms)->parms().coeff_modulus().size()
                  << " correction_factor=" << outputs.front().correction_factor()
                  << " w=" << width << " input_pairs=" << inputPairs
                  << " span=" << span << " real_pairs=" << sender.mNumRealLayers
                  << " padded_pairs=" << sender.mNumLayers
                  << " pre_flood_min_bits=" << minimumPreFloodBudget
                  << " returned_min_bits=" << minimumNoiseBudget
                  << " fixture_flood_bits=" << params.floodBits
                  << " row_rotations=" << sender.mRowRotations
                  << " column_swaps=" << sender.mColumnSwaps
                  << " plain_mults=" << sender.mDirectMults + sender.mCrossMults
                  << " checked_slots=" << sender.getLayoutSize() << std::endl;
    }
};

} // namespace rlweOkvs

void dense_he_decode_test(const oc::CLP& cmd) {
    auto params = fixtureParams(cmd);
    std::vector<rlweOkvs::DecodeMode> modes{
        rlweOkvs::DecodeMode::OutputSwap, rlweOkvs::DecodeMode::OutputWrap};
    if (cmd.isSet("decode_mode")) {
        const auto mode = cmd.get<std::string>("decode_mode");
        requireDense(mode == "swap" || mode == "wrap", "decode_mode must be swap or wrap");
        modes = {mode == "wrap" ? rlweOkvs::DecodeMode::OutputWrap
                                 : rlweOkvs::DecodeMode::OutputSwap};
    }
    for (const auto mode : modes) {
        params.decodeMode = mode;
        rlweOkvs::DenseDecodeTestAccess::check(params, 1, 1, 2);
        rlweOkvs::DenseDecodeTestAccess::check(params, 3, 2, 1);
        rlweOkvs::DenseDecodeTestAccess::check(params, 9, 2, 2);
        rlweOkvs::DenseDecodeTestAccess::check(params, 29, 3, 6);
        // Many input pairs: block 127 touches pairs 63 and 64, then wraps.
        rlweOkvs::DenseDecodeTestAccess::check(params, 9, 65, 130);
    }
    std::cout << "PASS: production dense HE decode agrees with direct plaintext inner products; "
                 "both rows, boundary starts, repeated wraps, empty slots, padding pairs, "
                 "return levels, aligned correction factors and the packed return path" << std::endl;
}
