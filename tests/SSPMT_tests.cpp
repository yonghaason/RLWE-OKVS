#include "SSPMT_tests.h"
#include "benchmark_parameters.h"
#include "rlwe-okvs/sspmt.h"
#include "seal/util/numth.h"

#include "cryptoTools/Common/Defines.h"
#include "cryptoTools/Common/CLP.h"
#include "cryptoTools/Common/TestCollection.h"
#include "cryptoTools/Common/Timer.h"
#include "cryptoTools/Crypto/PRNG.h"
#ifdef COPROTO_ENABLE_BOOST
#include <coproto/Socket/AsioSocket.h>
#endif
#include "coproto/Socket/LocalAsyncSock.h"

#include "macoro/sync_wait.h"
#include "macoro/when_all.h"
#include "macoro/thread_pool.h"

#include <iostream>
#include <iomanip>
#include <cmath>
#include <sstream>
#include <vector>

using namespace std;
using namespace oc;
using namespace rlweOkvs;

namespace {
void benchmarkConfig(const oc::CLP& cmd, sspmtParams& params, u64 n) {
#ifdef RLWE_CRT32
    if (cmd.isSet("plain_crt")) params.setPlainCrt(cmd.get<int>("plain_crt") != 0);
#endif /* RLWE_CRT32 */
    // Public experiment overrides; the production default uses the H-spacing bound.
    params.bandWidth = cmd.getOr<u32>("w", params.bandWidth);
    params.bandExpansion = cmd.getOr<double>("m_r", params.bandExpansion);
    params.span_blocks = cmd.getOr<u32>("seq_span", params.span_blocks);
    if (cmd.isSet("decode_mode")) {
        const auto mode = cmd.get<std::string>("decode_mode");
        if (mode == "swap") params.decodeMode = DecodeMode::OutputSwap;
        else if (mode == "wrap") params.decodeMode = DecodeMode::OutputWrap;
        else throw std::invalid_argument("decode_mode must be swap or wrap");
    }
    if (cmd.isSet("he_nn")) {
        const auto degreeLog = cmd.get<int>("he_nn");
        if (degreeLog != 13 && degreeLog != 14)
            throw std::invalid_argument("he_nn must be 13 or 14");
        params.heNumSlots = 1U << degreeLog;
    }
    if (cmd.isSet("flood_bits")) {
        const auto bits = cmd.get<int>("flood_bits");
        if (bits < 0 || bits > 120)
            throw std::invalid_argument("flood_bits must be between 0 and 120");
        params.floodBits = static_cast<u32>(bits);
    }
    if (cmd.isSet("plain_bits")) {
        const auto bits = cmd.get<int>("plain_bits");
#ifndef RLWE_CRT32
        if (bits < 2 || bits > 60)
#else /* RLWE_CRT32 */
        if ((!params.hePlainCrt && (bits < 2 || bits > 60)) || (params.hePlainCrt && bits != 63))
#endif /* RLWE_CRT32 */
            throw std::invalid_argument("plain_bits must be between 2 and 60 in this SEAL build");
        params.hePlainModulusBits = static_cast<u32>(bits);
    }
    if (cmd.isSet("coeff_bits")) {
        const auto argument = cmd.get<std::string>("coeff_bits");
        std::istringstream input(argument);
        std::string token;
        std::vector<int> bits;
        while (std::getline(input, token, ',')) {
            if (token.empty() || token.find_first_not_of("0123456789") != std::string::npos)
                throw std::invalid_argument("coeff_bits must be comma-separated bit sizes");
            const auto value = std::stoul(token);
            if (value < 2 || value > 60)
                throw std::invalid_argument("coefficient bit sizes must be between 2 and 60");
            bits.push_back(static_cast<int>(value));
        }
        if (bits.size() < 3 || argument.back() == ',')
            throw std::invalid_argument("coeff_bits needs at least three primes");
        params.heCoeffModulus = std::move(bits);
    }
    seal::EncryptionParameters he(seal::scheme_type::bgv);
    he.set_poly_modulus_degree(params.heNumSlots);
    he.set_coeff_modulus(seal::CoeffModulus::Create(params.heNumSlots, params.heCoeffModulus));
#ifndef RLWE_CRT32
    he.set_plain_modulus(params.resolvePlainModulus());
#else /* RLWE_CRT32 */
    params.configurePlainModulus(he);
#endif /* RLWE_CRT32 */
    seal::SEALContext context(he, true, seal::sec_level_type::tc128);
    if (!context.parameters_set()) throw std::invalid_argument(context.parameter_error_message());
    auto returned = context.first_context_data();
    if (params.heReturnModuli < 2 || params.heReturnModuli > returned->parms().coeff_modulus().size())
        throw std::invalid_argument("invalid returned ciphertext modulus count");
    while (returned->parms().coeff_modulus().size() > params.heReturnModuli)
        returned = returned->next_context_data();
    // The deployed two-tier triple is certified for the deployed geometry
    // only: any geometry or policy override returns to the interval budget.
    if (cmd.isSet("ovf_layers")) {
        params.overflowLayers = cmd.get<u32>("ovf_layers");
        params.overflowShift = cmd.getOr<u32>("ovf_shift", params.overflowShift);
    } else if (cmd.isSet("padding_policy") || cmd.isSet("layers") || cmd.isSet("w") ||
               cmd.isSet("m_r") || cmd.isSet("seq_span") || cmd.isSet("he_nn") ||
               cmd.isSet("col_shift") || params.decodeMode != DecodeMode::OutputWrap) {
        params.overflowLayers = 0;
    }
    params.overflowFloodBits = cmd.getOr<u32>("ovf_flood_bits", params.overflowFloodBits);
    params.overflowPolicy = cmd.getOr<u32>("ovf_policy", params.overflowPolicy);
    const auto paddingPolicy = cmd.getOr<std::string>("padding_policy", "tight_h");
    if (paddingPolicy != "integrated" && paddingPolicy != "paper_n" &&
        paddingPolicy != "tight_n" && paddingPolicy != "tight_h")
        throw std::invalid_argument("padding_policy must be tight_h, integrated, paper_n or tight_n");
    const u64 m = oc::roundUpTo(params.bandExpansion * n, params.heNumSlots);
    const auto span = params.resolveSpanBlocks(n);
    params.span_blocks = span;
    params.useIntervalPairBudget = paddingPolicy == "tight_h";
    const auto integratedBudget = params.resolvePairBudget(n, m, span);
    // The reference formula uses this variant's full HE N, not N/2 or
    // capacity-two packing. Pin the selected public span and disable any
    // output-count override before evaluating the original formula.
    auto paperParams = params;
    paperParams.layerBudget = 0;
    paperParams.span_blocks = span;
    const auto paperBudget = paperParams.resolveLayerBudget(n);
    const auto tightBudget = paperParams.resolveIntervalBudget(n, m, span, 1);
    const auto tightPairBudget = paperParams.resolveIntervalBudget(n, m, span, 2);
    if (params.overflowLayers) {
        // Two-tier: the budget is mainLayers + overflowLayers, or -layers.
        if (cmd.isSet("layers")) params.layerBudget = cmd.get<u32>("layers");
        const auto outputs = params.resolveOutputBudget(n, m, span);
        std::cout << "SSPMT_TWO_TIER main=" << outputs - params.overflowLayers
                  << " overflow=" << params.overflowLayers
                  << " shift=" << params.overflowShift
                  << " overflow_flood_bits=" << params.overflowFloodBits
                  << " log2_bound=" << params.twoTierOverflowLogBound(
                         n, m, span, outputs - params.overflowLayers,
                         params.overflowLayers, params.overflowShift) / std::log(2.0L)
                  << std::endl;
    } else if (paddingPolicy == "tight_h") {
        params.layerBudget = tightPairBudget;
    } else if (paddingPolicy == "paper_n") {
        // Keep the established bound for the actual integrated geometry:
        // a larger public count only adds masked padding ciphertexts.
        if (paperBudget < integratedBudget)
            throw std::invalid_argument("paper_n budget " + std::to_string(paperBudget) +
                " is below the integrated geometry bound " + std::to_string(integratedBudget));
        params.layerBudget = paperBudget;
    } else if (paddingPolicy == "tight_n") {
        // The original one-row N geometry supplies the compared number.
        // Independently certify that number against the actual capacity-two
        // geometry; do not assume the original placement lemma transfers.
        if (tightBudget < tightPairBudget)
            throw std::invalid_argument("tight_n budget " + std::to_string(tightBudget) +
                " is below the paired interval certificate " + std::to_string(tightPairBudget));
        params.layerBudget = tightBudget;
    }
    std::cout << "SSPMT_PARAMS mode="
              << (params.decodeMode == DecodeMode::OutputWrap ? "output_wrap" : "output_swap")
              << " n=" << n << " N=" << params.heNumSlots
              << " H=" << params.heNumSlots / 2 << " m=" << m
              << " w=" << params.bandWidth << " expansion=" << params.bandExpansion
              << " zeta=" << span << " padding_policy=" << paddingPolicy
              << " integrated_outputs=" << integratedBudget << " paper_outputs=" << paperBudget
              << " tight_outputs=" << tightBudget << " tight_pair_outputs=" << tightPairBudget
              << " tight_log2_bound=" << paperParams.intervalOverflowLogBound(n, m, span, tightBudget, 1) / std::log(2.0L)
              << " tight_predecessor_log2_bound=" << (tightBudget ?
                     paperParams.intervalOverflowLogBound(n, m, span, tightBudget - 1, 1) / std::log(2.0L) : 0.0L)
              << " tight_selected_pair_log2_bound=" << paperParams.intervalOverflowLogBound(n, m, span, tightBudget, 2) / std::log(2.0L)
              << " selected_log2_bound=" << paperParams.intervalOverflowLogBound(n, m, span,
                     params.resolveOutputBudget(n, m, span), 2) / std::log(2.0L)
              << " selected_predecessor_log2_bound=" << paperParams.intervalOverflowLogBound(n, m, span,
                     params.resolveOutputBudget(n, m, span) - 1, 2) / std::log(2.0L)
              << " public_outputs=" << params.resolveOutputBudget(n, m, span)
              << " sequencing=global_alternating_first_fit row_map=aes128_fixedkey_rejection"
              << " flood_bits=" << params.floodBits << " plain_bits=" << params.hePlainModulusBits
#ifndef RLWE_CRT32
              << " indicator_bits=" << 40 + oc::log2ceil(n)
#else /* RLWE_CRT32 */
              << " indicator_bits=" << params.equalityBitLength(n)
#endif /* RLWE_CRT32 */
              << " false_positive_log2_bound=" << std::log2(static_cast<long double>(n)) -
#ifndef RLWE_CRT32
                     std::log2(static_cast<long double>(he.plain_modulus().value()))
              << " t=" << he.plain_modulus().value()
#else /* RLWE_CRT32 */
                     std::log2(static_cast<long double>(params.resolvePlainModulus().value()))
              << " t=" << params.resolvePlainModulus().value()
              << " plaintext_mode=" << (params.hePlainCrt ? "crt_split" : "prime")
              << " crt_factors=" << (params.hePlainCrt ? "2147565569,2148155393" : "none")
              << " plain_log2=" << std::setprecision(12) << std::log2(static_cast<long double>(params.resolvePlainModulus().value()))
              << " band_hash=" << (params.hePlainCrt ? "aes128_fixedkey_mulshift128_per_factor" : "aes128_fixedkey_mod_prime")
              << " indicator_sampling=" << (params.hePlainCrt ? "uniform_units" : "uniform_ring")
#endif /* RLWE_CRT32 */
              << " key_Q_bits=" << context.key_context_data()->total_coeff_modulus_bit_count()
              << " fresh_Q_bits=" << context.first_context_data()->total_coeff_modulus_bit_count()
              << " return_Q_bits=" << returned->total_coeff_modulus_bit_count()
              << " fast_plain_lift=" << context.first_context_data()->qualifiers().using_fast_plain_lift
              << " tc128=pass coeff_bits=";
    for (size_t i = 0; i < params.heCoeffModulus.size(); ++i)
        std::cout << (i ? "," : "") << params.heCoeffModulus[i];
    std::cout << " seed=" << cmd.getOr<u64>("seed", 0) << std::endl;
}

void refreshSelectedBudget(const oc::CLP& cmd, sspmtParams& params, u64 n) {
    const auto policy = cmd.getOr<std::string>("padding_policy", "tight_h");
    if (policy == "integrated" || cmd.isSet("layers") || params.overflowLayers) return;
    // Count one evaluation of the selected public formula inside timed init,
    // just as init normally evaluates the integrated formula. Preflight
    // validation and the conservative comparison stay outside the timer.
    auto reference = params;
    reference.layerBudget = 0;
    const u64 m = oc::roundUpTo(params.bandExpansion * n, params.heNumSlots);
    const auto budget = policy == "paper_n" ? reference.resolveLayerBudget(n) :
        reference.resolveIntervalBudget(n, m, params.span_blocks, policy == "tight_h" ? 2 : 1);
    if (budget != params.layerBudget)
        throw std::logic_error("timed selected budget differs from preflight");
    params.layerBudget = budget;
}
}


// End-to-end correctness of the full-layout RLWE-OKVS ss-PMT.
//
// Roles: the sender holds Y and drives the sequenced homomorphic decode; the
// receiver holds X and encodes the indicator OKVS. The output is a per-slot
// XOR share over the WHOLE L x N layout (no occupancy is revealed). A slot
// reconstructs to 1 iff the Y-item sitting there is in X, and empty slots
// reconstruct to 0, so the reconstructed bits sum to exactly |X n Y| -- which
// is the ground truth we check, without needing the sender's internal layout.
void sspmt_test(const oc::CLP& cmd)
{
    u64 n = cmd.getOr("n", 1ull << cmd.getOr("nn", 16));
    u64 nt = cmd.getOr("nt", 1);
    u64 inter = cmd.getOr("inter", n / 2);
    if (inter > n) throw std::invalid_argument("intersection exceeds set size");

    auto params = benchmarkParameters(n);
    params.bandWidth = cmd.getOr("w", params.bandWidth);
    params.bandExpansion = cmd.getOr("m_r", params.bandExpansion);
    params.span_blocks = cmd.getOr("seq_span", params.span_blocks);
    params.heReturnModuli = cmd.getOr("return_moduli", params.heReturnModuli);
    params.heFloodModuli = cmd.getOr("flood_moduli", params.heFloodModuli);
    benchmarkConfig(cmd, params, n);
    // EXPERIMENTAL column-shift placement; needs an explicit -layers budget.
    params.columnShift = cmd.getOr("col_shift", 0);
    if (cmd.isSet("layers")) params.layerBudget = cmd.get<u32>("layers");
    if (cmd.isSet("params_only") || cmd.isSet("print_config")) return;

    PRNG prng(block(9871234, 1276353 + cmd.getOr<u64>("seed", 0)));

    // X, Y distinct random, agreeing on exactly `inter` items.
    vector<block> X(n), Y(n);
    prng.get(X.data(), X.size());
    prng.get(Y.data(), Y.size());
    for (u64 i = 0; i < inter; ++i) Y[i] = X[i];

    macoro::thread_pool pool0;
    auto e0 = pool0.make_work();
    pool0.create_threads(nt);
    macoro::thread_pool pool1;
    auto e1 = pool1.make_work();
    pool1.create_threads(nt);

    auto socket = coproto::AsioSocket::makePair();
    // auto socket = coproto::LocalAsyncSocket::makePair();
    socket[0].setExecutor(pool0);
    socket[1].setExecutor(pool1);

    oc::Timer timer_s, timer_r;

    SspmtSender sender;
    SspmtReceiver recver;
    sender.setTimer(timer_s);
    recver.setTimer(timer_r);
    sender.init(n, n, params, prng.get());
    recver.init(n, n, params, prng.get());

    oc::BitVector ss, rs;

    auto p0 = sender.run(Y, ss, socket[0]);
    auto p1 = recver.run(X, rs, socket[1]);
    auto r = macoro::sync_wait(
        macoro::when_all_ready(std::move(p0) | macoro::start_on(pool0),
                               std::move(p1) | macoro::start_on(pool1)));
    std::get<0>(r).result();
    std::get<1>(r).result();

    const auto& expectedLayout = sender.getSlotToItem();

    if (ss.size() != rs.size())
        throw RTE_LOC;

    // Reconstruct: every slot's bit is the XOR of the two shares.
    oc::BitVector flags = ss;
    flags ^= rs;

    u64 matches = 0;
    for (u64 i = 0; i < flags.size(); ++i) {
        const bool expected = expectedLayout[i] != UINT32_MAX && expectedLayout[i] < inter;
        if (bool(flags[i]) != expected) throw std::runtime_error("incorrect membership slot");
        matches += flags[i];
    }

    if (matches != inter)
    {
        std::cout << "wrong match count: got " << matches
                  << ", expected " << inter << std::endl;
        throw RTE_LOC;
    }

    if (cmd.isSet("v"))
    {
        u64 L = sender.getNumLayers();
        u64 layout = sender.getLayoutSize();  // L * N
        std::cout << "n = " << n << ", intersection = " << inter << std::endl;
        std::cout << "L (layers) = " << L
                  << ", N (slots per ciphertext) = " << params.heNumSlots
                  << ", H (columns per row) = " << params.heNumSlots / 2
                  << ", L*N = " << layout << std::endl;
        std::cout << "equality instances / n = "
                  << static_cast<double>(layout) / n
                  << "  (this is the L*N / n_y blow-up)" << std::endl;
        std::cout << timer_s << std::endl;
        std::cout << timer_r << std::endl;
        double recvByte = socket[0].bytesReceived();
        double sentByte = socket[0].bytesSent();
        std::cout << recvByte / 1024.0 / 1024.0 << " + "
                  << sentByte / 1024.0 / 1024.0 << " = "
                  << (recvByte + sentByte) / 1024.0 / 1024.0 << " MB "
                  << std::endl;
    }
}

// The two parties communicate over TCP. The sender listens on the supplied
// address. After the timed protocol finishes, it sends its output shares to
// the receiver for verification against the generated inputs.
void sspmt_net_test(const oc::CLP& cmd)
{
    u64 n = cmd.getOr("n", 1ull << cmd.getOr("nn", 16));
    u64 nt = cmd.getOr("nt", 1);
    u64 inter = cmd.getOr("inter", n / 2);
    if (inter > n) throw std::invalid_argument("intersection exceeds set size");

    string role = cmd.getOr<string>("role", "");
    if (role != "sender" && role != "recver")
        throw oc::UnitTestSkipped(
            "sspmt_net_test needs -role sender|recver (and both processes "
            "must agree on -ip <sender-addr:port>, -nn, -inter)");
    bool isSender = (role == "sender");

    string ip = cmd.getOr<string>("ip", "127.0.0.1:1212");

    auto params = benchmarkParameters(n);
    params.bandWidth = cmd.getOr("w", params.bandWidth);
    params.bandExpansion = cmd.getOr("m_r", params.bandExpansion);
    params.span_blocks = cmd.getOr("seq_span", params.span_blocks);
    params.heReturnModuli = cmd.getOr("return_moduli", params.heReturnModuli);
    params.heFloodModuli = cmd.getOr("flood_moduli", params.heFloodModuli);
    benchmarkConfig(cmd, params, n);
    // EXPERIMENTAL column-shift placement; needs an explicit -layers budget.
    params.columnShift = cmd.getOr("col_shift", 0);
    if (cmd.isSet("layers")) params.layerBudget = cmd.get<u32>("layers");
    if (cmd.isSet("params_only") || cmd.isSet("print_config")) return;

    // Same fixed seed as sspmt_test: both processes regenerate identical
    // X, Y without communicating.
    PRNG prng(block(9871234, 1276353 + cmd.getOr<u64>("seed", 0)));
    vector<block> X(n), Y(n);
    prng.get(X.data(), X.size());
    prng.get(Y.data(), Y.size());
    for (u64 i = 0; i < inter; ++i) Y[i] = X[i];

    macoro::thread_pool pool;
    auto e = pool.make_work();
    pool.create_threads(nt);

    // The sender doubles as the TCP server.
    auto sock = coproto::asioConnect(ip, isSender);
    sock.setExecutor(pool);

    std::vector<u8> ready(1, 1);
    if (isSender) {
        macoro::sync_wait(sock.send(coproto::copy(ready)));
        macoro::sync_wait(sock.recv(ready));
    } else {
        macoro::sync_wait(sock.recv(ready));
        macoro::sync_wait(sock.send(coproto::copy(ready)));
    }
    macoro::sync_wait(sock.flush());
    const u64 baseSent = sock.bytesSent(), baseRecv = sock.bytesReceived();
    double observedTotalMs = 0, observedOfflineMs = 0;
    oc::Timer timer;
    oc::BitVector share;
    u64 setupSent = 0, setupRecv = 0;
    u64 protocolSent = 0, protocolRecv = 0;
    timer.setTimePoint("start");

    if (isSender)
    {
        SspmtSender sender;
        sender.setTimer(timer);
        sender.profileBegin(sock);
        refreshSelectedBudget(cmd, params, n);
        sender.init(n, n, params, block(555 + cmd.getOr<u64>("seed", 0), 1) /*reproducible party seed*/);
        auto setup = sender.setup(sock);
        macoro::sync_wait(std::move(setup) | macoro::start_on(pool));
        setupSent = sock.bytesSent() - baseSent;
        setupRecv = sock.bytesReceived() - baseRecv;

        auto p = sender.run(Y, share, sock);
        macoro::sync_wait(std::move(p) | macoro::start_on(pool));
        protocolSent = sock.bytesSent() - baseSent;
        protocolRecv = sock.bytesReceived() - baseRecv;

        observedTotalMs = sender.profileTotalMs();
        observedOfflineMs = sender.profileOfflineMs();
        sender.profilePrint(role);

        // Untimed: hand the receiver our share and expected bits so it can verify.
        std::vector<u8> buf(share.sizeBytes());
        memcpy(buf.data(), share.data(), buf.size());
        macoro::sync_wait(sock.send(coproto::copy(buf)));
        oc::BitVector expected(share.size());
        const auto& expectedLayout = sender.getSlotToItem();
        for (u64 i = 0; i < share.size(); ++i)
            expected[i] = expectedLayout[i] != UINT32_MAX && expectedLayout[i] < inter;
        std::vector<u8> expectedBuf(expected.data(), expected.data() + expected.sizeBytes());
        macoro::sync_wait(sock.send(coproto::copy(expectedBuf)));

        if (cmd.isSet("v"))
        {
            u64 L = sender.getNumLayers();
            u64 layout = sender.getLayoutSize();
            std::cout << "n = " << n << ", intersection = " << inter << std::endl;
            std::cout << "L (layers) = " << L
                      << ", N (slots per ciphertext) = " << params.heNumSlots
                      << ", H (columns per row) = " << params.heNumSlots / 2
                      << ", L*N = " << layout << std::endl;
            // Local benchmark diagnostics only; never sent to the other party.
            u64 realLayers = 0;
            const auto& slots = sender.getSlotToItem();
            for (u64 layer = 0; layer < L; ++layer)
                for (u64 bin = 0; bin < params.heNumSlots; ++bin)
                    if (slots[layer * params.heNumSlots + bin] != UINT32_MAX)
                    {
                        ++realLayers;
                        break;
                    }
            std::cout << "SSPMT_LAYERS zeta=" << params.resolveSpanBlocks(n)
                      << " real=" << realLayers << " padded=" << L
                      << " n=" << n << " slots=" << params.heNumSlots
                      << " w=" << params.bandWidth
                      << " expansion=" << params.bandExpansion << std::endl;
        }
    }
    else
    {
        SspmtReceiver recver;
        recver.setTimer(timer);
        recver.profileBegin(sock);
        refreshSelectedBudget(cmd, params, n);
        recver.init(n, n, params, block(555 + cmd.getOr<u64>("seed", 0), 2) /*reproducible party seed*/);
        auto setup = recver.setup(sock);
        macoro::sync_wait(std::move(setup) | macoro::start_on(pool));
        setupSent = sock.bytesSent() - baseSent;
        setupRecv = sock.bytesReceived() - baseRecv;

        auto p = recver.run(X, share, sock);
        macoro::sync_wait(std::move(p) | macoro::start_on(pool));
        protocolSent = sock.bytesSent() - baseSent;
        protocolRecv = sock.bytesReceived() - baseRecv;

        observedTotalMs = recver.profileTotalMs();
        observedOfflineMs = recver.profileOfflineMs();
        recver.profilePrint(role);

        std::vector<u8> buf(oc::divCeil(share.size(), 8));
        macoro::sync_wait(sock.recv(buf));
        oc::BitVector senderShare(buf.data(), share.size());
        std::vector<u8> expectedBuf(buf.size());
        macoro::sync_wait(sock.recv(expectedBuf));
        oc::BitVector expected(expectedBuf.data(), share.size());

        oc::BitVector flags = share;
        flags ^= senderShare;
        u64 matches = 0;
        for (u64 i = 0; i < flags.size(); ++i) {
            if (bool(flags[i]) != bool(expected[i]))
                throw std::runtime_error("incorrect membership slot " + std::to_string(i));
            matches += flags[i];
        }
        if (matches != inter)
        {
            std::cout << "wrong match count: got " << matches
                      << ", expected " << inter << std::endl;
            throw RTE_LOC;
        }
        std::cout << "verified: |X n Y| = " << matches << " slots=" << flags.size() << " exact=pass" << std::endl;
    }

    // coproto aborts if the socket is destroyed with operations still in
    // flight; drain it before it goes out of scope.
    macoro::sync_wait(sock.flush());

    if (cmd.isSet("v"))
    {
        std::cout << "[" << role << "]" << std::endl;
        std::cout << timer << std::endl;
        const double MB = 1024 * 1024;
        const double offline = double(setupSent + setupRecv) / MB;
        const double total = double(protocolSent + protocolRecv) / MB;
        std::cout << "comm (this party's view): offline " << offline
                  << " MB + online " << (total - offline) << " MB = "
                  << total << " MB   (sent " << double(protocolSent) / MB
                  << ", recv " << double(protocolRecv) / MB << ")"
                  << std::endl;
        std::cout << std::setprecision(6)
                  << "SSPMT_METRICS role=" << role
                  << " offline_bytes=" << (setupSent + setupRecv)
                  << " total_bytes=" << (protocolSent + protocolRecv)
                  << " total_sent_bytes=" << protocolSent
                  << " total_recv_bytes=" << protocolRecv
                  << " offline_ms=" << observedOfflineMs
                  << " online_ms=" << (observedTotalMs - observedOfflineMs)
                  << " total_ms=" << observedTotalMs << std::endl;
    }
}
