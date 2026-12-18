#include "Noise_tests.h"
#include "rlwe-okvs/sspmt.h"
#include "rlwe-okvs/okvs.h"
#include "cryptoTools/Crypto/RandomOracle.h"
#include "seal/util/ntt.h"
#include "seal/util/polyarithsmallmod.h"
#include "seal/util/uintarithsmallmod.h"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {
void requireNoise(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

std::string blockText(oc::block value) {
    std::ostringstream out;
    out << value;
    return out.str();
}

std::string coeffText(const std::vector<int>& bits) {
    std::ostringstream out;
    for (size_t i = 0; i < bits.size(); ++i) out << (i ? "," : "") << bits[i];
    return out.str();
}

unsigned ceilLog2(uint64_t value) {
    return value <= 1 ? 0 : std::bit_width(value - 1);
}

uint64_t fieldSample(oc::PRNG& rng, uint64_t modulus) {
    const uint64_t threshold = (uint64_t(0) - modulus) % modulus;
    uint64_t value;
    do { value = rng.get<uint64_t>(); } while (value < threshold);
    return value % modulus;
}

struct ExactNoise {
    unsigned __int128 maximumPhase = 0;
    unsigned __int128 phaseQ = 0;
    uint64_t maximum = 0;
    long double squareSum = 0;
    uint64_t coefficients = 0;
};

// Exact BGV error in the centered-message convention. For ciphertexts with
// two RNS primes, phase c0+c1*s and CRT reconstruction fit unsigned __int128.
// Check phase mod t == correction_factor * expected_plaintext mod t before
// dividing (phase-centered_message) by t. Thus a wrong output or an incorrect
// factor cannot silently become a plausible noise measurement.
ExactNoise exactNoise(const seal::Ciphertext& ciphertext,
                      const seal::SecretKey& secret,
                      const seal::SEALContext& context,
                      const seal::Plaintext& expected) {
    const auto data = context.get_context_data(ciphertext.parms_id());
    const auto& moduli = data->parms().coeff_modulus();
    const size_t N = data->parms().poly_modulus_degree();
    requireNoise(moduli.size() == 2 && ciphertext.size() == 2 && ciphertext.is_ntt_form(),
                 "exact noise extractor requires size-two two-prime BGV ciphertext");
    requireNoise(!expected.is_ntt_form() && expected.coeff_count() <= N,
                 "expected plaintext must be in coefficient form");
    const uint64_t t = (data->parms().plain_modulus_is_crt() ? data->parms().plain_modulus_product() : data->parms().plain_modulus().value());
    const seal::Modulus scalarT(t);
    const uint64_t q0 = moduli[0].value(), q1 = moduli[1].value();
    const unsigned __int128 Q = static_cast<unsigned __int128>(q0) * q1;
    uint64_t inverse;
    requireNoise(seal::util::try_invert_uint_mod(q0, moduli[1], inverse),
                 "noncoprime CRT moduli");
    std::vector<uint64_t> phase(N * 2);
    for (size_t j = 0; j < 2; ++j) {
        auto target = phase.data() + j * N;
        seal::util::dyadic_product_coeffmod(ciphertext.data(1) + j * N,
            secret.data().data() + j * N, N, moduli[j], target);
        seal::util::add_poly_coeffmod(target, ciphertext.data(0) + j * N,
            N, moduli[j], target);
        seal::util::inverse_ntt_negacyclic_harvey(target, data->small_ntt_tables()[j]);
    }
    ExactNoise result;
    result.phaseQ = Q;
    for (size_t i = 0; i < N; ++i) {
        const uint64_t difference = seal::util::sub_uint_mod(
            phase[N + i], phase[i] % q1, moduli[1]);
        const uint64_t multiple = seal::util::multiply_uint_mod(difference, inverse, moduli[1]);
        const unsigned __int128 unsignedPhase = phase[i] + static_cast<unsigned __int128>(q0) * multiple;
        const __int128 centeredPhase = unsignedPhase > Q / 2
            ? -static_cast<__int128>(Q - unsignedPhase) : static_cast<__int128>(unsignedPhase);
        result.maximumPhase = std::max(result.maximumPhase, centeredPhase < 0
            ? static_cast<unsigned __int128>(-centeredPhase) : static_cast<unsigned __int128>(centeredPhase));
        __int128 residue = centeredPhase % static_cast<__int128>(t);
        if (residue < 0) residue += t;
        const uint64_t expectedCoefficient = i < expected.coeff_count() ? expected[i] : 0;
        const uint64_t corrected = seal::util::multiply_uint_mod(expectedCoefficient,
            ciphertext.correction_factor(), scalarT);
        requireNoise(residue == static_cast<__int128>(corrected),
                     "BGV phase residue disagrees with expected plaintext and correction factor");
        if (residue > static_cast<__int128>(t / 2)) residue -= t;
        const __int128 numerator = centeredPhase - residue;
        requireNoise(numerator % static_cast<__int128>(t) == 0,
                     "BGV error is not an integer multiple of plaintext modulus");
        const __int128 error = numerator / static_cast<__int128>(t);
        const unsigned __int128 magnitude = error < 0
            ? static_cast<unsigned __int128>(-error) : static_cast<unsigned __int128>(error);
        requireNoise(magnitude <= std::numeric_limits<uint64_t>::max(), "BGV noise exceeds uint64");
        const uint64_t absolute = static_cast<uint64_t>(magnitude);
        result.maximum = std::max(result.maximum, absolute);
        result.squareSum += static_cast<long double>(absolute) * absolute;
        ++result.coefficients;
    }
    return result;
}

// BGV error of a ciphertext at any level, for an error below half of the
// first prime. Modulo every prime q_j the error equals (phase - m) / t for
// the centered message m. The value recovered from the first prime must
// satisfy this relation modulo every other prime; a larger error or a wrong
// plaintext fails that check.
ExactNoise smallNoise(const seal::Ciphertext& ciphertext,
                      const seal::SecretKey& secret,
                      const seal::SEALContext& context,
                      const seal::Plaintext& expected, uint64_t t) {
    const auto data = context.get_context_data(ciphertext.parms_id());
    const auto& moduli = data->parms().coeff_modulus();
    const size_t N = data->parms().poly_modulus_degree(), L = moduli.size();
    requireNoise(L >= 2 && ciphertext.size() == 2 && ciphertext.is_ntt_form(),
                 "noise extractor requires a size-two BGV ciphertext with at least two primes");
    requireNoise(!expected.is_ntt_form() && expected.coeff_count() <= N,
                 "expected plaintext must be in coefficient form");
    std::vector<uint64_t> phase(N * L), tInverse(L);
    for (size_t j = 0; j < L; ++j) {
        auto target = phase.data() + j * N;
        seal::util::dyadic_product_coeffmod(ciphertext.data(1) + j * N,
            secret.data().data() + j * N, N, moduli[j], target);
        seal::util::add_poly_coeffmod(target, ciphertext.data(0) + j * N,
            N, moduli[j], target);
        seal::util::inverse_ntt_negacyclic_harvey(target, data->small_ntt_tables()[j]);
        requireNoise(seal::util::try_invert_uint_mod(t % moduli[j].value(), moduli[j], tInverse[j]),
                     "plaintext modulus is not invertible modulo a ciphertext prime");
    }
    ExactNoise result;
    for (size_t i = 0; i < N; ++i) {
        const uint64_t message = i < expected.coeff_count() ? expected[i] : 0;
        const uint64_t corrected = static_cast<uint64_t>(
            static_cast<unsigned __int128>(message) * ciphertext.correction_factor() % t);
        const bool negative = corrected > t / 2;  // centered message is corrected - t
        __int128 error = 0;
        for (size_t j = 0; j < L; ++j) {
            const auto& q = moduli[j];
            uint64_t messageResidue = corrected % q.value();
            if (negative) messageResidue = seal::util::sub_uint_mod(messageResidue, t % q.value(), q);
            const uint64_t value = seal::util::multiply_uint_mod(
                seal::util::sub_uint_mod(phase[j * N + i], messageResidue, q), tInverse[j], q);
            if (j == 0) {
                error = value > q.value() / 2 ? -static_cast<__int128>(q.value() - value)
                                              : static_cast<__int128>(value);
            } else {
                __int128 residue = error % static_cast<__int128>(q.value());
                if (residue < 0) residue += q.value();
                requireNoise(static_cast<uint64_t>(residue) == value,
                             "BGV error exceeds half of the first prime or the plaintext is wrong");
            }
        }
        const uint64_t absolute = static_cast<uint64_t>(error < 0 ? -error : error);
        result.maximum = std::max(result.maximum, absolute);
        result.squareSum += static_cast<long double>(absolute) * absolute;
        ++result.coefficients;
    }
    return result;
}

struct TrialResult {
    unsigned __int128 postMaximumPhase = 0, phaseQ = 0;
    uint64_t preMax = 0, maskMax = 0, postMax = 0, checkedSlots = 0;
    uint64_t mainPreMax = 0, ovfPreMax = 0;
    uint32_t ovfMaxRotations = 0;
    int preBudget = std::numeric_limits<int>::max();
    int postBudget = std::numeric_limits<int>::max();
};
}

namespace rlweOkvs {
// Test-only access; neither secret-key diagnostics nor unmasked ciphertexts
// are sent through the network or added to the production protocol.
struct NoiseProfileTestAccess {
    static void checkExtractor(SspmtSender& sender, const seal::SecretKey& secret) {
        const auto context = sender.mContext->get_context_data(sender.mReturnParms);
        const auto& moduli = context->parms().coeff_modulus();
        const size_t N = sender.mNumSlots;
        const uint64_t t = sender.mModulus.value();
        seal::Plaintext expected;
        expected.resize(N);
        seal::Ciphertext synthetic;
        synthetic.resize(*sender.mContext, sender.mReturnParms, 2);
        synthetic.is_ntt_form() = true;
        synthetic.correction_factor() = sender.mReturnCorrectionFactor;
        std::fill_n(synthetic.data(), synthetic.size() * N * moduli.size(), uint64_t(0));
        const int64_t errors[] = {-65537, 65536, 0, -1, 17, -17, 12345, -54321};
        const uint64_t messages[] = {0, t / 2, t - 1, 1};
        uint64_t exactSquares = 0;
        for (size_t i = 0; i < N; ++i) {
            expected[i] = messages[i % 4];
            const uint64_t corrected = seal::util::multiply_uint_mod(expected[i],
                synthetic.correction_factor(), sender.mModulus);
            const __int128 centered = corrected > t / 2
                ? static_cast<__int128>(corrected) - t : corrected;
            const int64_t error = errors[i % 8];
            exactSquares += static_cast<uint64_t>(error * error);
            // Construct the prescribed phase directly in signed128 arithmetic;
            // c1=0 makes it independent of the secret key and encryption code.
            const __int128 phase = centered + static_cast<__int128>(t) * error;
            for (size_t j = 0; j < moduli.size(); ++j) {
                __int128 residue = phase % static_cast<__int128>(moduli[j].value());
                if (residue < 0) residue += moduli[j].value();
                synthetic.data(0)[j * N + i] = static_cast<uint64_t>(residue);
            }
        }
        for (size_t j = 0; j < moduli.size(); ++j)
            seal::util::ntt_negacyclic_harvey(synthetic.data(0) + j * N,
                context->small_ntt_tables()[j]);
        const auto measured = exactNoise(synthetic, secret, *sender.mContext, expected);
        requireNoise(measured.maximum == 65537 && measured.coefficients == N &&
                         measured.squareSum == static_cast<long double>(exactSquares),
                     "exact noise CRT/sign/factor extractor failed known-error fixture");
        // A centered norm is always <Q/2, even after wrapping. Show that
        // the independent expected-plaintext residue oracle rejects wrap.
        if (context->parms().plain_modulus_is_crt()) {
            const unsigned __int128 Q = static_cast<unsigned __int128>(moduli[0].value()) * moduli[1].value();
            const uint64_t belowError = static_cast<uint64_t>((Q / 2) / t);
            seal::Plaintext zero;
            for (unsigned crossing = 0; crossing < 2; ++crossing) {
                std::fill_n(synthetic.data(), synthetic.size() * N * moduli.size(), uint64_t(0));
                const unsigned __int128 phase = static_cast<unsigned __int128>(t) * (belowError + crossing);
                for (size_t j = 0; j < moduli.size(); ++j) {
                    synthetic.data(0)[j * N] = static_cast<uint64_t>(phase % moduli[j].value());
                    seal::util::ntt_negacyclic_harvey(synthetic.data(0) + j * N, context->small_ntt_tables()[j]);
                }
                bool rejected = false;
                ExactNoise edge;
                try { edge = exactNoise(synthetic, secret, *sender.mContext, zero); }
                catch (const std::runtime_error&) { rejected = true; }
                requireNoise(rejected == bool(crossing), "phase-wrap oracle did not distinguish Q/2 boundary");
                if (!crossing) requireNoise(edge.maximum == belowError, "incorrect below-Q/2 fixture");
            }
            std::cout << "NOISE_WRAP_CHECK below_half_Q=pass above_half_Q=rejected exact=pass" << std::endl;
        }
        std::cout << "NOISE_EXTRACTOR_CHECK max_abs_e=65537 coefficients=" << N
                  << " sum_squared_e=" << exactSquares << " exact=pass" << std::endl;
    }

    static TrialResult trial(const sspmtParams& params, uint32_t n, uint64_t seed, uint32_t trialIndex) {
        const auto begun = std::chrono::steady_clock::now();
        const oc::block inputSeed(0x13528fc, seed);
        const oc::block senderSeed(0x78c40271, seed);
        oc::PRNG inputsRng(inputSeed), sessionRng(oc::block(0x78c40272, seed));
        std::vector<oc::block> X(n), Y(n);
        inputsRng.get(X.data(), X.size());
        inputsRng.get(Y.data(), Y.size());
        std::copy_n(X.begin(), n / 2, Y.begin());
        const oc::block rowSeed = sessionRng.get<oc::block>();
        SspmtSender sender;
        sender.init(n, n, params, senderSeed);
        sender.mRowMapSeed = rowSeed;
        requireNoise(sender.mContext->first_context_data()->qualifiers().sec_level == seal::sec_level_type::tc128,
                     "HE parameters failed tc128 validation");

        // SEAL's ordinary system-seeded factory samples fresh, independent key
        // and encryption randomness. Input/session seeds are reproducible;
        // the key fingerprint records that distinct keys were used per trial.
        seal::KeyGenerator keygen(*sender.mContext);
        const auto secret = keygen.secret_key();
        seal::PublicKey publicKey;
        keygen.create_public_key(publicKey);
        keygen.create_galois_keys(std::vector<int>{1, 0}, sender.mGaloisKeys);
        sender.mEncryptor = std::make_unique<seal::Encryptor>(*sender.mContext, publicKey);
        seal::Encryptor inputEncryptor(*sender.mContext, secret);
        seal::Decryptor decryptor(*sender.mContext, secret);
        if (trialIndex == 1) checkExtractor(sender, secret);
        oc::RandomOracle fingerprintHash(16);
        fingerprintHash.Update(secret.data().data(), secret.data().coeff_count());
        oc::block keyFingerprint;
        fingerprintHash.Final(keyFingerprint.data());
        sender.buildFloodedMasks();

        const uint64_t t = sender.mModulus.value();
        uint64_t indicator;
        do { indicator = fieldSample(sessionRng, t); } while (!indicator || (params.hePlainCrt && (indicator % params.crtFactors[0] == 0 || indicator % params.crtFactors[1] == 0)));
        PrimeFieldOkvs okvs;
        okvs.init(n, sender.mM, sender.mW, sender.mModulus);
        okvs.setRowMapSeed(rowSeed);
        std::vector<uint64_t> values(n, indicator), encoded(sender.mM), expected(n);
        requireNoise(okvs.encode(X, values, encoded), "OKVS encoding failed");
        okvs.decode(Y, encoded, expected);
        for (uint32_t i = 0; i < n; ++i)
            requireNoise((expected[i] == indicator) == (i < n / 2),
                         "direct OKVS result disagrees with expected membership");

        std::vector<std::vector<seal::Ciphertext>> inputs(sender.mNumBatch);
        std::vector<uint64_t> slots(sender.mNumSlots);
        seal::Plaintext plaintext;
        for (uint32_t pair = 0; pair < sender.mNumBatch; ++pair) {
            for (uint32_t row = 0; row < 2; ++row)
                for (uint32_t col = 0; col < sender.mRowSlots; ++col)
                    slots[size_t(row) * sender.mRowSlots + col] =
                        encoded[size_t(col) * sender.mNumBlocks + 2 * pair + row];
            sender.mBatchEncoder->encode(slots, plaintext);
            inputs[pair].resize(1);
            inputEncryptor.encrypt_symmetric(plaintext, inputs[pair][0]);
        }
        sender.preprocess(Y);
        sender.prepareRotations(inputs);
        requireNoise(sender.mRowRotations == 0, "output-wrap unexpectedly prepared input rotations");
        // Diagnostic only: repeated terms using the same encrypted input have
        // correlated fresh noise. Small-block geometries may wrap repeatedly.
        // The public analytical bound must cover this count independently of
        // these realized inputs; do not calibrate a guarantee from this sample.
        uint64_t maxInputContributions = 0, maxEffectiveDiagonals = 0, maxDistinctInputs = 0;
        std::vector<uint32_t> contributions(sender.mNumBatch);
        for (const auto& terms : sender.mDecodeTerms) {
            std::fill(contributions.begin(), contributions.end(), 0);
            for (const auto& term : terms)
                contributions[term.inputPair] += uint32_t(term.direct || term.directRaw) +
                                                 uint32_t(term.cross || term.crossRaw);
            uint64_t effective = 0, distinct = 0;
            for (const auto count : contributions) {
                maxInputContributions = std::max<uint64_t>(maxInputContributions, count);
                effective += uint64_t(count) * count;
                distinct += count != 0;
            }
            maxEffectiveDiagonals = std::max(maxEffectiveDiagonals, effective);
            maxDistinctInputs = std::max(maxDistinctInputs, distinct);
        }
        // The computation noise is measured at the level where the sender
        // floods. When that level is above the return level, a diagnostic
        // pass stops the decode there; the pass that follows is the
        // unmodified one and yields the returned ciphertexts.
        std::vector<seal::Ciphertext> outputs, floodLevelOutputs;
        const bool floodAboveReturn = sender.mFloodParms != sender.mReturnParms;
        if (floodAboveReturn) {
            const auto returnParms = sender.mReturnParms;
            sender.mReturnParms = sender.mFloodParms;
            sender.encrypted_decode(inputs, floodLevelOutputs, 0, sender.mNumLayers);
            sender.mReturnParms = returnParms;
            sender.mRowRotations = sender.mColumnSwaps = 0;
            sender.mDirectMults = sender.mCrossMults = 0;
        }
        sender.encrypted_decode(inputs, outputs, 0, sender.mNumLayers);
        requireNoise(outputs.size() == sender.mLayerBudget, "wrong public ciphertext count");

        TrialResult result;
        std::vector<uint64_t> decoded, packedCoeffs;
        std::string packedOutput;
        seal::Plaintext expectedPlain;
        for (uint32_t layer = 0; layer < sender.mNumLayers; ++layer) {
            for (uint32_t slot = 0; slot < sender.mNumSlots; ++slot) {
                const uint32_t item = sender.mSlotToItem[size_t(layer) * sender.mNumSlots + slot];
                slots[slot] = item == UINT32_MAX ? 0 : expected[item];
            }
            sender.mBatchEncoder->encode(slots, expectedPlain);
            if (!sender.mLayerIsPadding[layer]) {
                auto computation = floodAboveReturn ? floodLevelOutputs[layer] : outputs[layer];
                sender.mEvaluator->sub_inplace(computation, sender.mFloodedMasks[layer]);
                const auto measured = smallNoise(computation, secret, *sender.mContext, expectedPlain, t);
                result.preMax = std::max(result.preMax, measured.maximum);
                const bool isOverflow = sender.mOverflowLayers &&
                    layer >= sender.mNumLayers - sender.mOverflowLayers;
                if (isOverflow) {
                    result.ovfPreMax = std::max(result.ovfPreMax, measured.maximum);
                    for (const auto& term : sender.mDecodeTerms[layer])
                        result.ovfMaxRotations = std::max(result.ovfMaxRotations, term.wrap);
                } else {
                    result.mainPreMax = std::max(result.mainPreMax, measured.maximum);
                }
                result.preBudget = std::min(result.preBudget, decryptor.invariant_noise_budget(computation));
            }
            for (uint32_t slot = 0; slot < sender.mNumSlots; ++slot)
                slots[slot] = seal::util::add_uint_mod(slots[slot],
                    sender.mMasks[size_t(layer) * sender.mNumSlots + slot], sender.mModulus);
            sender.mBatchEncoder->encode(slots, expectedPlain);
            const auto post = exactNoise(outputs[layer], secret, *sender.mContext, expectedPlain);
            result.postMax = std::max(result.postMax, post.maximum);
            result.postMaximumPhase = std::max(result.postMaximumPhase, post.maximumPhase);
            result.phaseQ = post.phaseQ;
            result.postBudget = std::min(result.postBudget, decryptor.invariant_noise_budget(outputs[layer]));
            decryptor.decrypt(outputs[layer], plaintext);
            sender.mBatchEncoder->decode(plaintext, decoded);
            requireNoise(decoded == slots, "decrypted physical slots disagree with full-field oracle");
            // The transmitted form: rescaled to 72 bits and decrypted by the
            // receiver's codec.
            packedOutput.clear();
            sender.mReturnCodec.pack(outputs[layer], packedOutput);
            sender.mReturnCodec.decrypt(packedOutput.data(), secret.data().data(), packedCoeffs);
            plaintext.parms_id() = seal::parms_id_zero;
            plaintext.resize(sender.mNumSlots);
            std::copy_n(packedCoeffs.data(), sender.mNumSlots, plaintext.data());
            sender.mBatchEncoder->decode(plaintext, decoded);
            requireNoise(decoded == slots, "packed output disagrees with full-field oracle");
            result.checkedSlots += slots.size();

            // Sample the actual public encrypt_zero operation separately,
            // without adding flooding. These fresh mask noises are calibration
            // samples, not the masks subtracted from the production outputs.
            seal::Ciphertext maskSample;
            sender.mEncryptor->encrypt_zero(sender.mFloodParms, maskSample);
            maskSample.correction_factor() = sender.mFloodCorrectionFactor;
            seal::Plaintext zero;
            const auto mask = smallNoise(maskSample, secret, *sender.mContext, zero, t);
            result.maskMax = std::max(result.maskMax, mask.maximum);
        }
        // Integer bit-count subtraction can report zero with positive
        // fractional headroom. Exact plaintext residues and every decoded
        // physical slot were checked above; the centered norm is diagnostic,
        // not an independent proof that a phase never wrapped modulo Q.
        requireNoise(result.preBudget > 0 && 2 * result.postMaximumPhase < result.phaseQ,
                     "noise diagnostic or exact phase check failed");
        const auto ret = sender.mContext->get_context_data(sender.mReturnParms);
        const auto fresh = sender.mContext->first_context_data();
        // Every data prime beyond the flooding level is removed before flooding.
        const size_t floodModuli = sender.mContext->get_context_data(sender.mFloodParms)
            ->parms().coeff_modulus().size();
        long double ratio = 1.0L;
        for (size_t i = floodModuli; i < fresh->parms().coeff_modulus().size(); ++i)
            ratio /= fresh->parms().coeff_modulus()[i].value();
        const long double tail = std::sqrt(2.0L * ((42.0L * std::log(2.0L)) +
            std::log(static_cast<long double>(sender.mNumSlots) * sender.mNumLayers)));
        const long double amplitude = static_cast<long double>(t) * 0.5L *
            std::sqrt(static_cast<long double>((sender.mW + sender.mSpanBlocks) * sender.mNumSlots)) * ratio;
        const long double paperB = tail * std::sqrt(3.2L * 3.2L * amplitude * amplitude + sender.mNumSlots / 18.0L);
        const long double cbdB = tail * std::sqrt(10.5L * amplitude * amplitude + sender.mNumSlots / 18.0L);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count();
        std::cout << std::setprecision(14)
            << "NOISE_TRIAL trial=" << trialIndex << " seed=" << seed
            << " n=" << n << " N=" << sender.mNumSlots << " H=" << sender.mRowSlots
            << " m=" << sender.mM << " w=" << sender.mW << " zeta=" << sender.mSpanBlocks
            << " expansion=" << params.bandExpansion << " plain_bits=" << params.hePlainModulusBits
            << " Lprime=" << sender.mNumLayers << " real=" << sender.mNumRealLayers
            << " coeff_bits=" << coeffText(params.heCoeffModulus) << " flood_bits=" << params.floodBits
            << " pre_max_abs_e=" << result.preMax << " pre_ceil_log2_e=" << ceilLog2(result.preMax)
            << " main_pre_log2_e=" << std::log2(static_cast<long double>(result.mainPreMax))
            << " ovf_pre_log2_e=" << (result.ovfPreMax ? std::log2(static_cast<long double>(result.ovfPreMax)) : 0.0L)
            << " ovf_max_rotations=" << result.ovfMaxRotations
            << " mask_max_abs_e=" << result.maskMax << " post_max_abs_e=" << result.postMax
            << " pre_min_budget=" << result.preBudget << " post_min_budget=" << result.postBudget
            << " post_phase_norm_hi=" << uint64_t(result.postMaximumPhase >> 64)
            << " post_phase_norm_lo=" << uint64_t(result.postMaximumPhase)
            << " q_hi=" << uint64_t(result.phaseQ >> 64) << " q_lo=" << uint64_t(result.phaseQ)
            << " post_phase_margin=" << static_cast<long double>(result.phaseQ) / (2 * static_cast<long double>(result.postMaximumPhase))
            << " paper_B=" << paperB << " cbd_B=" << cbdB
            << " flood_moduli=" << floodModuli
            << " exact_slots=" << result.checkedSlots << " exact=pass"
            << " input_seed=" << blockText(inputSeed) << " sender_seed=" << blockText(senderSeed)
            << " row_seed=" << blockText(rowSeed) << " key_fingerprint=" << blockText(keyFingerprint)
            << " he_randomness=system fresh_Q_bits=" << fresh->total_coeff_modulus_bit_count()
            << " return_Q_bits=" << ret->total_coeff_modulus_bit_count()
            << " plaintext_mode=" << (params.hePlainCrt ? "crt_split" : "prime")
            << " crt_factors=" << (params.hePlainCrt ? "2147565569,2148155393" : "none")
            << " rank_fields=" << (params.hePlainCrt ? 2 : 1) << " rank_check=pass"
            << " t=" << t << " q0=" << ret->parms().coeff_modulus()[0].value()
            << " q1=" << ret->parms().coeff_modulus()[1].value()
            << " qdrop=" << fresh->parms().coeff_modulus().back().value()
            << " row_rotations=" << sender.mRowRotations << " column_swaps=" << sender.mColumnSwaps
            << " plain_mults=" << sender.mDirectMults + sender.mCrossMults
            << " max_input_contributions=" << maxInputContributions
            << " max_effective_diagonals=" << maxEffectiveDiagonals
            << " max_distinct_inputs=" << maxDistinctInputs
            << " seconds=" << seconds << std::endl;
        return result;
    }
};
}

void noise_profile_test(const oc::CLP& cmd) {
    const auto nn = cmd.getOr<int>("nn", 20);
    requireNoise(nn == 16 || nn == 18 || nn == 20 || nn == 22,
                 "noise profiling supports nn=16,18,20,22");
    const uint32_t n = uint32_t(1) << nn;
    rlweOkvs::sspmtParams params;
    params.initialize(n);
    if (cmd.isSet("plain_crt")) params.setPlainCrt(cmd.get<int>("plain_crt") != 0);
    params.span_blocks = cmd.getOr<uint32_t>("seq_span", params.span_blocks);
    params.floodBits = cmd.getOr<uint32_t>("flood_bits", params.floodBits);
    requireNoise(params.floodBits <= 120, "flood bits exceed supported sampler range");
    const auto heNn = cmd.getOr<int>("he_nn", 13);
    requireNoise(heNn == 13 || heNn == 14, "he_nn must be 13 or 14");
    params.heNumSlots = uint32_t(1) << heNn;
    const auto plainBits = cmd.getOr<int>("plain_bits", params.hePlainModulusBits);
    requireNoise(params.hePlainCrt ? plainBits == 63 : (plainBits >= 2 && plainBits <= 60),
                 "plain_bits must be between 2 and 60 in this SEAL build");
    params.hePlainModulusBits = static_cast<uint32_t>(plainBits);
    params.bandWidth = cmd.getOr<uint32_t>("w", params.bandWidth);
    params.bandExpansion = cmd.getOr<double>("m_r", params.bandExpansion);
    requireNoise(std::isfinite(params.bandExpansion) && params.bandExpansion >= 1.0 && params.bandWidth,
                 "invalid OKVS expansion or width");
    params.heReturnModuli = cmd.getOr<uint32_t>("return_moduli", 2);
    params.heFloodModuli = cmd.getOr<uint32_t>("flood_moduli", params.heFloodModuli);
    params.decodeMode = rlweOkvs::DecodeMode::OutputWrap;
    if (cmd.isSet("coeff_bits")) {
        std::istringstream stream(cmd.get<std::string>("coeff_bits"));
        std::string token;
        params.heCoeffModulus.clear();
        while (std::getline(stream, token, ',')) {
            requireNoise(!token.empty() && token.find_first_not_of("0123456789") == std::string::npos,
                         "invalid coefficient bit list");
            const auto bits = std::stoi(token);
            requireNoise(bits >= 2 && bits <= 60, "coefficient bits outside valid range");
            params.heCoeffModulus.push_back(bits);
        }
    }
    requireNoise(params.heCoeffModulus.size() >= 4 && params.heReturnModuli == 2,
                 "noise profiler requires at least three fresh primes and two return primes");
    params.span_blocks = params.resolveSpanBlocks(n);
    const uint64_t m = oc::roundUpTo(params.bandExpansion * n, params.heNumSlots);
    if (cmd.isSet("layers")) params.layerBudget = cmd.get<uint32_t>("layers");
    if (cmd.isSet("w") || cmd.isSet("m_r") || cmd.isSet("seq_span") || cmd.isSet("he_nn") ||
        (cmd.isSet("layers") && !cmd.isSet("ovf_layers")))
        params.overflowLayers = cmd.getOr<uint32_t>("ovf_layers", 0);
    params.overflowLayers = cmd.getOr<uint32_t>("ovf_layers", params.overflowLayers);
    params.overflowShift = cmd.getOr<uint32_t>("ovf_shift", params.overflowShift);
    params.overflowDebugDelay = cmd.getOr<uint32_t>("ovf_debug_delay", 0);
    params.overflowFloodBits = cmd.getOr<uint32_t>("ovf_flood_bits", params.overflowFloodBits);
    const auto budget = params.resolveOutputBudget(n, m, params.span_blocks);
    seal::EncryptionParameters he(seal::scheme_type::bgv);
    he.set_poly_modulus_degree(params.heNumSlots);
    he.set_coeff_modulus(seal::CoeffModulus::Create(params.heNumSlots, params.heCoeffModulus));
    params.configurePlainModulus(he);
    seal::SEALContext context(he, true, seal::sec_level_type::tc128);
    requireNoise(context.parameters_set(), "invalid HE parameters or tc128 security level");
    const auto fresh = context.first_context_data();
    auto returned = fresh;
    while (returned->parms().coeff_modulus().size() > params.heReturnModuli)
        returned = returned->next_context_data();
    const uint32_t trials = cmd.getOr<uint32_t>("noise_trials", 100);
    const uint64_t start = cmd.getOr<uint64_t>("noise_seed_start", 1);
    requireNoise(trials > 0 && start <= UINT64_MAX - trials, "invalid noise trial range");
    std::cout << "NOISE_PARAMS n=" << n << " N=" << params.heNumSlots << " H=" << params.heNumSlots / 2
              << " m=" << m << " w=" << params.bandWidth << " expansion=" << params.bandExpansion
              << " plain_bits=" << params.hePlainModulusBits << " zeta=" << params.span_blocks
              << " Lprime=" << budget << " t=" << params.resolvePlainModulus().value()
              << " fresh_Q_bits=" << fresh->total_coeff_modulus_bit_count()
              << " return_Q_bits=" << returned->total_coeff_modulus_bit_count() << " tc128=pass"
              << " coeff_bits=" << coeffText(params.heCoeffModulus) << " flood_bits=" << params.floodBits
              << " flood_moduli=" << (params.heFloodModuli ? params.heFloodModuli : params.heReturnModuli)
              << " flood_sampler=sum_of_three_uniform"
              << " trials=" << trials << " seed_start=" << start
              << " plaintext_mode=" << (params.hePlainCrt ? "crt_split" : "prime")
              << " crt_factors=" << (params.hePlainCrt ? "2147565569,2148155393" : "none")
              << " indicator_bits=" << params.equalityBitLength(n)
              << " band_hash=" << (params.hePlainCrt ? "aes128_fixedkey_mulshift128_per_factor" : "aes128_fixedkey_mod_prime")
              << " indicator_sampling=" << (params.hePlainCrt ? "uniform_units" : "uniform_ring")
              << " mode=output_wrap timing=local_HE_with_diagnostics gmw=disabled network=disabled"
              << " sampler=centered_binomial_21_21 sigma_squared=10.5" << std::endl;
    if (cmd.isSet("params_only") || cmd.isSet("print_config")) return;
    TrialResult maximum;
    for (uint32_t i = 0; i < trials; ++i) {
        const auto current = rlweOkvs::NoiseProfileTestAccess::trial(params, n, start + i, i + 1);
        maximum.preMax = std::max(maximum.preMax, current.preMax);
        maximum.maskMax = std::max(maximum.maskMax, current.maskMax);
        maximum.postMax = std::max(maximum.postMax, current.postMax);
        maximum.postMaximumPhase = std::max(maximum.postMaximumPhase, current.postMaximumPhase);
        maximum.phaseQ = current.phaseQ;
        maximum.preBudget = std::min(maximum.preBudget, current.preBudget);
        maximum.postBudget = std::min(maximum.postBudget, current.postBudget);
        maximum.checkedSlots += current.checkedSlots;
    }
    std::cout << "NOISE_SUMMARY n=" << n << " N=" << params.heNumSlots
              << " trials=" << trials << " seed_start=" << start
              << " coeff_bits=" << coeffText(params.heCoeffModulus) << " flood_bits=" << params.floodBits
              << " pre_max_abs_e=" << maximum.preMax << " pre_ceil_log2_e=" << ceilLog2(maximum.preMax)
              << " mask_max_abs_e=" << maximum.maskMax << " post_max_abs_e=" << maximum.postMax
              << " pre_min_budget=" << maximum.preBudget << " post_min_budget=" << maximum.postBudget
              << " post_phase_norm_hi=" << uint64_t(maximum.postMaximumPhase >> 64)
              << " post_phase_norm_lo=" << uint64_t(maximum.postMaximumPhase)
              << " q_hi=" << uint64_t(maximum.phaseQ >> 64) << " q_lo=" << uint64_t(maximum.phaseQ)
              << " post_phase_margin=" << static_cast<long double>(maximum.phaseQ) / (2 * static_cast<long double>(maximum.postMaximumPhase))
              << " exact_slots=" << maximum.checkedSlots << " exact=pass" << std::endl;
}
