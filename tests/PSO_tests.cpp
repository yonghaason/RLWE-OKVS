#include "PSO_tests.h"
#include "benchmark_parameters.h"
#include "pso.h"
#ifdef COPROTO_ENABLE_BOOST
#include <coproto/Socket/AsioSocket.h>
#endif
#include "cryptoTools/Common/CLP.h"
#include "cryptoTools/Common/TestCollection.h"
#include "cryptoTools/Common/Timer.h"
#include "cryptoTools/Crypto/PRNG.h"
#include "cryptoTools/Crypto/RandomOracle.h"
#include "macoro/sync_wait.h"
#include "macoro/when_all.h"
#include "macoro/thread_pool.h"
#include "seal/seal.h"
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using namespace oc;
using namespace seal;
using namespace rlweOkvs;

namespace {

// This is the same public parameter/preflight calculation as SSPMT_tests.cpp.
// Keep protocol measurement changes local to the PSO benchmark fixture.
void benchmarkConfig(const oc::CLP& cmd, sspmtParams& params, u64 n, const std::string& protocol, u64 inter, u64 threshold) {
#ifdef RLWE_CRT32
    if (cmd.isSet("plain_crt")) params.setPlainCrt(cmd.get<int>("plain_crt") != 0);
#endif /* RLWE_CRT32 */
    // Public experiment overrides; the production default uses the H-spacing bound.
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
    std::cout << "PSO_PARAMS mode="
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
    std::cout << " seed=" << cmd.getOr<u64>("seed", 0)
              << " protocol=" << protocol << " role=" << cmd.getOr<string>("role", "local")
              << " intersection=" << inter
              << " threshold=" << threshold << " threshold_comparison=ge"
              << " input_bits=64 payload_bits=32 payload_max=999 payload_arithmetic=mod2_32 expected_no_wrap=1"
              << " payload_scheme=splitmix64_domain_mod1000_v1"
              << " input_scheme=splitmix64_permutation_v1"
              << " protocol_randomness=system_independent row_seed_policy=receiver_random"
              << " return_moduli=" << params.heReturnModuli
              << " nt=" << cmd.getOr<u64>("nt", 1) << std::endl;
}

void refreshSelectedBudget(const oc::CLP& cmd, sspmtParams& params, u64 n) {
    const auto policy = cmd.getOr<std::string>("padding_policy", "tight_h");
    if (policy == "integrated" || params.overflowLayers) return;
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

// Each operation below is a bijection on uint64_t. Distinct input labels
// therefore remain distinct, including at n=2^22. The high half stays zero
// because the unchanged PSU protocol uses it as a validity tag.
u64 fixturePermutation(u64 value) {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

struct PsoConfig {
    string protocol;
    u64 n = 0, nt = 1, inter = 0, seed = 0;
    u32 threshold = 0;
    bool paramsOnly = false;
    vector<block> X, Y;
    vector<u32> payloads;
    u64 expectedSum = 0;
    string differenceDigest;
    sspmtParams params;

    PsoConfig(const CLP& cmd, string name) : protocol(std::move(name)) {
        const int nn = cmd.getOr<int>("nn", 16);
        if (nn < 1 || nn > 30) throw invalid_argument("nn must be between 1 and 30");
        n = cmd.getOr<u64>("n", 1ull << nn);
        nt = cmd.getOr<u64>("nt", 1);
        inter = cmd.getOr<u64>("inter", n / 2);
        seed = cmd.getOr<u64>("seed", 0);
        if (!n || n > numeric_limits<u32>::max() || inter > n || !nt)
            throw invalid_argument("invalid PSO n/intersection/thread count");
        const u64 chosenThreshold = protocol == "psi_threshold" ?
            cmd.getOr<u64>("t", max<u64>(1, inter)) : 0;
        if (chosenThreshold > numeric_limits<u32>::max() ||
            (protocol == "psi_threshold" && chosenThreshold == 0))
            throw invalid_argument("threshold must be in [1,2^32-1]");
        threshold = static_cast<u32>(chosenThreshold);
        params = benchmarkParameters(n);
        params.bandWidth = cmd.getOr<u32>("w", params.bandWidth);
        params.bandExpansion = cmd.getOr<double>("m_r", params.bandExpansion);
        params.span_blocks = cmd.getOr<u32>("seq_span", params.span_blocks);
        params.heReturnModuli = cmd.getOr<u32>("return_moduli", params.heReturnModuli);
        if (!params.bandWidth || !isfinite(params.bandExpansion) || params.bandExpansion <= 1)
            throw invalid_argument("PSO requires positive width and expansion greater than one");
        if (cmd.isSet("L")) throw invalid_argument("use a certified padding_policy instead of -L");
        benchmarkConfig(cmd, params, n, protocol, inter, threshold);
        paramsOnly = cmd.isSet("params_only") || cmd.isSet("print_config");
        if (paramsOnly) return;
        X.resize(n); Y.resize(n);
        for (u64 i = 0; i < n; ++i) {
            X[i] = block(0, fixturePermutation(i ^ seed));
            Y[i] = i < inter ? X[i] : block(0, fixturePermutation((n + i) ^ seed));
        }
        if (protocol == "psi_sum") {
            payloads.resize(n);
            for (u64 i = 0; i < n; ++i) {
                payloads[i] = fixturePermutation(i ^ seed ^ 0x50534f5f5041594cULL) % 1000;
                if (i < inter) expectedSum += payloads[i];
            }
            if (expectedSum > numeric_limits<u32>::max())
                throw invalid_argument("test payload sum exceeds protocol's uint32 arithmetic");
        }
    }

    void verifyDifference(const vector<block>& actual) {
        if (actual.size() != n - inter) throw runtime_error("PSU difference size mismatch");
        vector<u64> expected, observed;
        expected.reserve(n - inter);
        observed.reserve(actual.size());
        for (u64 i = inter; i < n; ++i) expected.push_back(Y[i].mData[0]);
        for (const auto& item : actual) {
            if (item.mData[1] != 0) throw runtime_error("PSU output has invalid high64 tag");
            observed.push_back(item.mData[0]);
        }
        sort(expected.begin(), expected.end());
        sort(observed.begin(), observed.end());
        if (expected != observed) throw runtime_error("PSU output differs from exact Y minus X");
        static_assert(std::endian::native == std::endian::little);
        RandomOracle hash(32);
        hash.Update(reinterpret_cast<const u8*>(observed.data()), observed.size() * sizeof(u64));
        array<u8, 32> digest{};
        hash.Final(digest.data());
        ostringstream encoded;
        for (u8 byte : digest) encoded << hex << setfill('0') << setw(2) << unsigned(byte);
        differenceDigest = encoded.str();
    }

    void verified(u64 expected, u64 actual) const {
        if (expected != actual) throw runtime_error(protocol + " result mismatch");
        cout << "PSO_VERIFY protocol=" << protocol << " exact=pass"
             << " expected=" << expected << " actual=" << actual
             << " intersection=" << inter << " threshold=" << threshold
             << " output_semantics=" << (protocol == "psu" ? "Y_minus_X" :
                 protocol == "psi_card" ? "intersection_cardinality" :
                 protocol == "psi_sum" ? "intersection_payload_sum_mod2_32" : "cardinality_ge_threshold")
             << " seed=" << seed;
        if (protocol == "psu")
            cout << " output_digest=" << differenceDigest << " expected_digest=" << differenceDigest
                 << " digest_scheme=blake2b256_sorted_u64_le";
        cout << endl;
    }
};

struct PsoFixture : PsoConfig {
    macoro::thread_pool pool0, pool1;
    optional<macoro::thread_pool::work> e0, e1;
    array<coproto::AsioSocket, 2> socket;
    Timer timer_s, timer_r;

    PsoFixture(const CLP& cmd, const string& name) : PsoConfig(cmd, name) {
        if (paramsOnly) return;
        socket = coproto::AsioSocket::makePair();
        e0 = pool0.make_work(); pool0.create_threads(nt);
        e1 = pool1.make_work(); pool1.create_threads(nt);
        socket[0].setExecutor(pool0); socket[1].setExecutor(pool1);
    }
    template <typename P0, typename P1> void runBoth(P0&& p0, P1&& p1) {
        auto r = macoro::sync_wait(macoro::when_all_ready(
            std::move(p0) | macoro::start_on(pool0),
            std::move(p1) | macoro::start_on(pool1)));
        std::get<0>(r).result(); std::get<1>(r).result();
    }
    template <typename S, typename R> void setup(S& sender, R& receiver) {
        sender.setTimer(timer_s); receiver.setTimer(timer_r);
        sender.initWithParam(n, n, params, sysRandomSeed());
        receiver.initWithParam(n, n, params, sysRandomSeed());
        timer_s.setTimePoint("start"); timer_r.setTimePoint("start");
        runBoth(sender.setup(socket[0]), receiver.setup(socket[1]));
        runBoth(socket[0].flush(), socket[1].flush());
    }
    void finish(const CLP& cmd) {
        runBoth(socket[0].flush(), socket[1].flush());
        if (cmd.isSet("v")) cout << timer_s << '\n' << timer_r << endl;
    }
};

struct NetPsoFixture : PsoConfig {
    using Clock = chrono::steady_clock;
    string role;
    bool isSender = false;
    macoro::thread_pool pool;
    optional<macoro::thread_pool::work> e;
    coproto::AsioSocket sock;
    Timer timer;
    u64 offlineSent = 0, offlineRecv = 0, onlineSent = 0, onlineRecv = 0;
    double offlineMs = 0, onlineMs = 0;

    NetPsoFixture(const CLP& cmd, const string& name) : PsoConfig(cmd, name) {
        if (paramsOnly) return;
        role = cmd.getOr<string>("role", "");
        if (role != "sender" && role != "recver")
            throw UnitTestSkipped("PSO network test requires -role sender|recver");
        isSender = role == "sender";
        e = pool.make_work(); pool.create_threads(nt);
        sock = coproto::asioConnect(cmd.getOr<string>("ip", "127.0.0.1:1212"), isSender);
        sock.setExecutor(pool);
        // Excluded one-byte rendezvous: neither startup nor TCP establishment
        // belongs to protocol cost. Both roles begin with no pending sends.
        vector<u8> ready(1, 1);
        if (isSender) { runOne(sock.send(coproto::copy(ready))); runOne(sock.recv(ready)); }
        else { runOne(sock.recv(ready)); runOne(sock.send(coproto::copy(ready))); }
        runOne(sock.flush());
    }
    template <typename P> void runOne(P&& task) {
        macoro::sync_wait(std::move(task) | macoro::start_on(pool));
    }
    template <typename Party, typename Online>
    void measure(const CLP& cmd, Party& party, Online&& online) {
        party.setTimer(timer);
        // Fresh private randomness is independent at the two endpoints. Public
        // row-map seeds are sampled and exchanged by unchanged production code.
        const block privateSeed = sysRandomSeed();
        const u64 baseSent = sock.bytesSent(), baseRecv = sock.bytesReceived();
        timer.setTimePoint("start");
        const auto begin = Clock::now();
        refreshSelectedBudget(cmd, params, n);
        party.initWithParam(n, n, params, privateSeed);
        runOne(party.setup(sock));
        runOne(sock.flush());
        const auto boundary = Clock::now();
        const u64 setupSent = sock.bytesSent(), setupRecv = sock.bytesReceived();
        runOne(online());
        runOne(sock.flush());
        const auto end = Clock::now();
        const u64 finalSent = sock.bytesSent(), finalRecv = sock.bytesReceived();
        offlineMs = chrono::duration<double, milli>(boundary - begin).count();
        onlineMs = chrono::duration<double, milli>(end - boundary).count();
        offlineSent = setupSent - baseSent; offlineRecv = setupRecv - baseRecv;
        onlineSent = finalSent - setupSent; onlineRecv = finalRecv - setupRecv;
        // Validation and reporting occur only after these snapshots.
    }
    void report(const CLP& cmd) {
        cout << setprecision(12)
             << "PSO_METRICS protocol=" << protocol << " role=" << role
             << " offline_ms=" << offlineMs << " online_ms=" << onlineMs
             << " total_ms=" << offlineMs + onlineMs
             << " offline_sent_bytes=" << offlineSent << " offline_recv_bytes=" << offlineRecv
             << " online_sent_bytes=" << onlineSent << " online_recv_bytes=" << onlineRecv
             << " total_sent_bytes=" << offlineSent + onlineSent
             << " total_recv_bytes=" << offlineRecv + onlineRecv
             << " offline_bytes=" << offlineSent + offlineRecv
             << " online_bytes=" << onlineSent + onlineRecv
             << " total_bytes=" << offlineSent + offlineRecv + onlineSent + onlineRecv
             << " clock=steady scope=init_setup_and_online"
             << " excludes=input_generation_ready_handshake_validation_reporting" << endl;
        if (cmd.isSet("v")) cout << '[' << role << "]\n" << timer << endl;
    }
};
}

void psu_test(const CLP& cmd) {
    PsoFixture f(cmd, "psu"); if (f.paramsOnly) return;
    PsuSender sender; PsuReceiver receiver; f.setup(sender, receiver);
    vector<block> difference;
    f.runBoth(sender.run(f.Y, f.socket[0]), receiver.run(f.X, difference, f.socket[1]));
    f.verifyDifference(difference); f.verified(f.n - f.inter, difference.size()); f.finish(cmd);
}
void psi_card_test(const CLP& cmd) {
    PsoFixture f(cmd, "psi_card"); if (f.paramsOnly) return;
    PsiCardSender sender; PsiCardReceiver receiver; f.setup(sender, receiver);
    u64 value = 0;
    f.runBoth(sender.run(f.Y, f.socket[0]), receiver.run(f.X, value, f.socket[1]));
    f.verified(f.inter, value); f.finish(cmd);
}
void psi_sum_test(const CLP& cmd) {
    PsoFixture f(cmd, "psi_sum"); if (f.paramsOnly) return;
    PsiSumSender sender; PsiSumReceiver receiver; f.setup(sender, receiver);
    u64 value = 0;
    f.runBoth(sender.run(f.Y, f.payloads, f.socket[0]), receiver.run(f.X, value, f.socket[1]));
    f.verified(f.expectedSum, value); f.finish(cmd);
}
void psi_threshold_test(const CLP& cmd) {
    PsoFixture f(cmd, "psi_threshold"); if (f.paramsOnly) return;
    PsiThresholdSender sender; PsiThresholdReceiver receiver; f.setup(sender, receiver);
    bool value = false;
    f.runBoth(sender.run(f.Y, f.threshold, f.socket[0]),
              receiver.run(f.X, f.threshold, value, f.socket[1]));
    f.verified(f.inter >= f.threshold, value); f.finish(cmd);
}
void psu_net_test(const CLP& cmd) {
    NetPsoFixture f(cmd, "psu"); if (f.paramsOnly) return;
    if (f.isSender) {
        PsuSender sender;
        f.measure(cmd, sender, [&] { return sender.run(f.Y, f.sock); });
    } else {
        PsuReceiver receiver; vector<block> difference;
        f.measure(cmd, receiver, [&] { return receiver.run(f.X, difference, f.sock); });
        f.verifyDifference(difference); f.verified(f.n - f.inter, difference.size());
    }
    f.report(cmd);
}
void psi_card_net_test(const CLP& cmd) {
    NetPsoFixture f(cmd, "psi_card"); if (f.paramsOnly) return;
    if (f.isSender) {
        PsiCardSender sender;
        f.measure(cmd, sender, [&] { return sender.run(f.Y, f.sock); });
    } else {
        PsiCardReceiver receiver; u64 value = 0;
        f.measure(cmd, receiver, [&] { return receiver.run(f.X, value, f.sock); });
        f.verified(f.inter, value);
    }
    f.report(cmd);
}
void psi_sum_net_test(const CLP& cmd) {
    NetPsoFixture f(cmd, "psi_sum"); if (f.paramsOnly) return;
    if (f.isSender) {
        PsiSumSender sender;
        f.measure(cmd, sender, [&] { return sender.run(f.Y, f.payloads, f.sock); });
    } else {
        PsiSumReceiver receiver; u64 value = 0;
        f.measure(cmd, receiver, [&] { return receiver.run(f.X, value, f.sock); });
        f.verified(f.expectedSum, value);
    }
    f.report(cmd);
}
void psi_threshold_net_test(const CLP& cmd) {
    NetPsoFixture f(cmd, "psi_threshold"); if (f.paramsOnly) return;
    if (f.isSender) {
        PsiThresholdSender sender;
        f.measure(cmd, sender, [&] { return sender.run(f.Y, f.threshold, f.sock); });
    } else {
        PsiThresholdReceiver receiver; bool value = false;
        f.measure(cmd, receiver, [&] { return receiver.run(f.X, f.threshold, value, f.sock); });
        f.verified(f.inter >= f.threshold, value);
    }
    f.report(cmd);
}
