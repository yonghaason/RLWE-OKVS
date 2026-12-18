#pragma once
#include <optional>
#include <array>
#include "rlwe-okvs/sspmt_profile.h"
#include "cryptoTools/Common/Defines.h"
#include "cryptoTools/Common/block.h"
#include "cryptoTools/Common/BitVector.h"
#include "cryptoTools/Crypto/PRNG.h"
#include "cryptoTools/Common/Timer.h"
#include "cryptoTools/Network/Channel.h"
#include "coproto/coproto.h"

#include "seal/seal.h"

#include "GMW/Gmw.h"
#include "rlwe-okvs/sspmt_opt.h"

using namespace std;
using namespace seal;
using namespace oc;

namespace rlweOkvs
{
    using Proto = coproto::task<>;
    using Socket = coproto::Socket;

    enum class DecodeMode { OutputSwap, OutputWrap };

    struct sspmtParams {
        // OutputWrap moves within-row rotations after the plaintext products.
        DecodeMode decodeMode = DecodeMode::OutputWrap;
        u32 heNumSlots = 1 << 13;
        std::vector<int> heCoeffModulus;
        // The final coefficient prime is reserved for key switching.
        // Return two primes by default, consuming the extra level before flooding.
        u32 heReturnModuli = 2;
        // Number of primes at which the sender floods; 0 means the return
        // level. A larger value floods first and then switches down.
        u32 heFloodModuli = 0;
        bool hePlainCrt = false;
        void setPlainCrt(bool enabled) {
            if (hePlainCrt != enabled) {
                hePlainCrt = enabled;
                hePlainModulusBits = enabled ? 63 : 60;
            }
        }
        static constexpr std::array<uint64_t, 2> crtFactors{2147565569ULL, 2148155393ULL};
        seal::Modulus resolvePlainModulus() const;
        void configurePlainModulus(seal::EncryptionParameters& parms) const;
        u32 equalityBitLength(u64 n) const { return hePlainCrt ? 63 : 40 + oc::log2ceil(n); }
        u32 hePlainModulusBits;
        u32 bandWidth;
        // Blocks a layer may span. Left at 0 both parties derive it from the
        // public parameters; see resolveSpanBlocks().
        u32 span_blocks = 0;
        double bandExpansion;
        // Number of output ciphertexts (two-row pairs) transmitted. At zero,
        // dense init uses resolveOutputBudget(); an explicit override is for
        // experiments and has no automatically certified overflow bound.
        u32 layerBudget = 0;
        // EXPERIMENTAL. An item of column c may be placed in output columns
        // c, c-1, ..., c-columnShift (cyclic); the decode undoes the offset
        // with the same +1 row rotations as OutputWrap. No overflow bound is
        // certified for this placement: pair it with an explicit layerBudget.
        u32 columnShift = 0;
        // Two-tier layout. The first mainLayers outputs are main layers on a
        // public, evenly spaced window schedule with no column shift; an item
        // that finds no free slot of its own column there goes to one of the
        // overflowLayers full-range outputs, where it may sit up to
        // overflowShift columns to the left. initialize() sets the deployed
        // triple for the sender set size twoTierQueries; its failure bound is
        // twoTierOverflowLogBound(). An explicit layerBudget replaces
        // mainLayers by layerBudget - overflowLayers (experiments only).
        u32 mainLayers = 0;
        u32 overflowLayers = 0;
        u32 overflowShift = 0;
        u64 twoTierQueries = 0;
        bool twoTierActive(u64 queryCount) const {
            return overflowLayers && (layerBudget || queryCount == twoTierQueries);
        }
        // Natural logarithm of the bound on the probability that the two-tier
        // sequencing of queryCount uniformly placed items fails:
        //   2 * [ sum_{k=1}^{H-D} H * Pr(S_k > 2*Lo*(k+D)) + Pr(S_H > 2*Lo*H) + H*delta ],
        // where S_k sums k independent per-column overflows under Poisson
        // cell counts of rate queryCount / (okvsLength - bandWidth + 1), each
        // probability is bounded by Chernoff, and delta is the probability
        // mass that the finite tables drop. Public parameters only.
        long double twoTierOverflowLogBound(u64 queryCount, u64 okvsLength,
                                            u32 spanBlocks, u32 mainLayerCount,
                                            u32 overflowLayerCount,
                                            u32 shift) const;
        // Flooding width of the overflow outputs; 0 means floodBits. They
        // sum more diagonals than a main output, so their bound is larger.
        u32 overflowFloodBits = 0;
        // Overflow placement: 0 own column first, shifted items in the high
        // layers (falls back to 2); 1 queue order, shifted items in the high
        // layers; 2 plain queue order; 3 queue order, then local moves that
        // reduce the number of distinct plaintext terms.
        u32 overflowPolicy = 3;
        // Diagnostics only: hold every overflow item back this many columns,
        // so the overflow outputs exercise that many chained row rotations.
        u32 overflowDebugDelay = 0;
        // Statistical security parameter for the layer budget.
        u32 layerBudgetLambda = 40;
        // Masks share the computation's
        // return correction factor, avoiding noise-amplifying factor balancing.
        // Functional noise diagnostics are not a circuit-privacy proof.
        u32 floodBits = 52;

        // Baseline one-row budget, retained for reference sequencing tests.
        // The number of layers to transmit for a sender set of size n: the
        // explicit layerBudget when set, otherwise a count that the optimal
        // sequencing of n uniformly placed items fits into except with
        // probability at most 2^-layerBudgetLambda. It is a function of the
        // public parameters alone, so both parties derive the same value
        // without communicating -- the realized layer count depends on the
        // sender's set, so sending that would leak.
        //
        // Derivation. A layer is a window of span_blocks consecutive blocks
        // with capacity one per bin, so a multiset of window starts admits all
        // items iff Hall's condition holds for every block interval J of
        // length g: the windows overlapping J must number at least the largest
        // per-bin item count inside J. Laying windows down at a uniform
        // density rho satisfies every constraint once
        // rho*(g+span_blocks) - 1 >= D(g) for all g, where D(g) bounds that
        // per-bin count. D(g) is the exact upper binomial quantile of
        // Bin(n, g/positionRange) at the union-adjusted level
        // 2^-lambda / (heNumSlots * b^2) -- one budget share per (bin,
        // position, length) constraint -- and the window count is then
        // ceil(rho * (b + span_blocks)).
        u32 resolveLayerBudget(u64 n) const;

        // Select the interval-family U2 bound by default; individual interval
        // caps remain available as a comparison. Explicit layerBudget wins.
        bool useIntervalPairBudget = true;
        u32 resolveOutputBudget(u64 queryCount, u64 okvsLength,
                                u32 spanBlocks) const;

        // Individual-interval comparison budget for capacity-two packing.
        // spanBlocks is fixed by the caller; this does not retune the span.
        u32 resolvePairBudget(u64 queryCount, u64 okvsLength,
                              u32 spanBlocks) const;

        // Interval-family union bound from the supplied L' appendix. Capacity
        // one uses N columns (the literal paper geometry); capacity two uses
        // H=N/2 columns and the derived paired-interval certificate. This only
        // selects a public padding count; it does not change the sequencer.
        u32 resolveIntervalBudget(u64 queryCount, u64 okvsLength,
                                  u32 spanBlocks, u32 capacity) const;
        // Natural logarithm of the same union bound, before clipping at one.
        // Ignores layerBudget so callers can certify an explicit count.
        long double intervalOverflowLogBound(u64 queryCount, u64 okvsLength,
                                             u32 spanBlocks, u32 budget,
                                             u32 capacity) const;

        // Public span selection on the actual H=N/2 columns and capacity-two
        // geometry. Select the widest W within spanTimeSlack of the minimum of
        //     pairBudget(W) / pairBudgetFloor + spanCostRatio * W.
        // The cost coefficients retain the baseline calibration; this is a
        // public heuristic, not a claim of optimal dense runtime. span_blocks
        // overrides it explicitly. No realized input layout is inspected.
        u32 resolveSpanBlocks(u64 n) const;
        // Retained calibration of one decode diagonal over one baseline layer,
        // in units of its GMW plus returned ciphertext. At n = 2^20 a layer
        // costs 34.6 ms (least-squares over the budget across four spans) and
        // a diagonal 61.5 us (the decode's slope in W, divided by L_real).
        double spanCostRatio = 1.8e-3;
        // How far past the time optimum to ride the plateau for the smaller
        // transcript. One percent of the layer-cost term.
        double spanTimeSlack = 0.01;
        // Load the deployed parameters for a balanced set size.
        void initialize(int n);
    };

    class SspmtSender: public oc::TimerAdapter, public SspmtProfile
    {
        friend struct DenseDecodeTestAccess;
        friend struct NoiseProfileTestAccess;

        oc::PRNG mPrng;
        oc::block mRowMapSeed = oc::ZeroBlock;
        Modulus mModulus;
        uint32_t mEqualityBits = 0;
        uint64_t mNumSlots;
        unique_ptr<Evaluator> mEvaluator;
        unique_ptr<BatchEncoder> mBatchEncoder;
        shared_ptr<SEALContext> mContext;

        uint32_t mN, mNreceiver, mM, mW, mNumBatch;
        uint32_t mRowSlots, mNumBlocks;
        DecodeMode mDecodeMode = DecodeMode::OutputSwap;
        seal::GaloisKeys mGaloisKeys;
        uint32_t mNumLayers;      // public padded output-ciphertext/pair count
        uint32_t mNumRealLayers;  // actual pair count; sender-private
        uint32_t mLayerBudget;
        uint32_t mSpanBlocks;
        std::vector<uint32_t> mItemToLayerIdx;
        std::vector<uint32_t> mItemToBlockIdx;
        std::vector<uint8_t> mItemToRowIdx;
        uint32_t mColumnShift = 0;
        uint32_t mOverflowLayers = 0, mOverflowShift = 0, mOverflowDebugDelay = 0;
        void sequenceTwoTier(const std::vector<uint32_t>& itemBin);
        std::vector<uint8_t> mItemToShift;
        std::vector<uint32_t> mLayerMinBlock;
        std::vector<uint32_t> mLayerMaxBlock;
        std::vector<uint8_t> mLayerIsPadding;

        // The layout itself: slot -> index of the item sitting there,
        // UINT32_MAX if empty, layer-major (slot = layer * mNumSlots + bin).
        // Also what the OT-based extensions (PSU, card-sum) use to address the
        // sender's payloads by slot.
        std::vector<uint32_t> mSlotToItem;
        // One mask per slot, layer-major: mask[lay * mNumSlots + bin]. The
        // equality runs over every slot of the pairs x N layout, so the occupancy
        // is never transmitted -- that disclosure is exactly the
        // layout-matching leak of the follow-up note (the receiver's band
        // hash is public, so it can predict its own items' slot columns).
        std::vector<uint64_t> mMasks;
        // Enc_pk(mask; e_flood) at the return level, one per layer, built
        // offline. Adding it to a decoded layer does the three jobs the
        // returned ciphertext needs at once: it re-randomizes the ciphertext
        // (the fresh u in the encryption of zero is what hides the fact that
        // the result is a fixed function of the receiver's own ciphertexts and
        // the sender's diagonals), it floods the computation noise, and it
        // applies the mask. A padding layer is just this ciphertext.
        std::vector<seal::Ciphertext> mFloodedMasks;

        struct DecodeTerm {
            uint32_t inputPair, wrap;
            // cross is encoded in the input row, before the output row swap.
            // OutputWrap also shifts both diagonals right by wrap columns;
            // the product is rotated left after combining its two rows.
            std::optional<seal::Plaintext> direct, cross;
            // Coefficient arrays in the plaintext arena (fused construction).
            const uint64_t* directRaw = nullptr;
            const uint64_t* crossRaw = nullptr;
        };
        opt::Arena mPlainArena;
        std::vector<std::vector<DecodeTerm>> mDecodeTerms;
        uint64_t mRowRotations = 0, mColumnSwaps = 0;
        uint64_t mDirectMults = 0, mCrossMults = 0, mEncodedDiagonals = 0;
        uint32_t maxWrapForPair(uint32_t pair) const;
        void prepareRotations(std::vector<std::vector<seal::Ciphertext>>& inputs);

        // The equality GMW. Its size is public (the layout is), so the
        // correlated randomness it needs can be produced before either set is
        // known -- see setup().
        volePSI::Gmw mGmw;
        bool mSetupDone = false;
        uint64_t mOTeBatchSize = 1ull << 17;

        unique_ptr<Encryptor> mEncryptor;
        seal::parms_id_type mReturnParms, mFloodParms;
        uint64_t mFloodCorrectionFactor = 1;
        uint64_t mReturnCorrectionFactor = 1;
        opt::ReturnCodec mReturnCodec;
        u32 mFloodBits;

        void initGmw();
        // c0 += t * e, where e is the sum of three independent uniform values on
        // [-2^floodBits, 2^floodBits) plus the carry of their fractional parts.
        void addFloodingNoise(seal::Ciphertext& ct, uint32_t floodBits);
        uint32_t mOverflowFloodBits = 0, mOverflowPolicy = 0;
        void buildFloodedMasks();

    public:
        static uint32_t sequencePairs(
            const std::vector<uint32_t>& itemBin,
            const std::vector<uint32_t>& itemBlock,
            uint32_t rowSlots, uint32_t spanBlocks,
            std::vector<uint32_t>& itemToPair,
            std::vector<uint8_t>& itemToRow,
            std::vector<uint32_t>& pairMinBlock,
            std::vector<uint32_t>& pairMaxBlock);

        // EXPERIMENTAL column-shift variant of sequencePairs: each item picks
        // the least advanced lane among both rows of columns bin-d,
        // d = 0..maxShift (cyclic), preferring the smaller d on ties.
        static uint32_t sequencePairsShift(
            const std::vector<uint32_t>& itemBin,
            const std::vector<uint32_t>& itemBlock,
            uint32_t rowSlots, uint32_t spanBlocks, uint32_t maxShift,
            std::vector<uint32_t>& itemToPair,
            std::vector<uint8_t>& itemToRow,
            std::vector<uint8_t>& itemToShift,
            std::vector<uint32_t>& pairMinBlock,
            std::vector<uint32_t>& pairMaxBlock);

        static uint32_t sequencePairsOptimal(
            const std::vector<uint32_t>& itemBin,
            const std::vector<uint32_t>& itemBlock,
            uint32_t rowSlots, uint32_t numBlocks, uint32_t spanBlocks,
            std::vector<uint32_t>& itemToPair,
            std::vector<uint8_t>& itemToRow,
            std::vector<uint32_t>& pairMinBlock,
            std::vector<uint32_t>& pairMaxBlock);
        // Combinatorial core of the sequencing: partition items (bin, block)
        // into layers such that each layer holds at most one item per bin and
        // the occupied blocks of a layer span at most spanBlocks consecutive
        // blocks. Processes blocks left to right, assigns each item to the
        // compatible layer with the smallest anchor block (earliest-expiring
        // first), and opens a new layer anchored at the current block when
        // none fits. It has matched the optimum on every instance measured
        // (Sequencing_test checks it against both the LP dual and
        // sequenceLayersOptimal), but that is an observation, not a proof --
        // sequencing() falls back to sequenceLayersOptimal if it ever
        // overshoots the budget. Returns the layer count and fills
        // itemToLayer / layerMinBlock / layerMaxBlock (resized internally).
        // Static so it can be exercised on its own, without HE state.
        static uint32_t sequenceLayers(
            const std::vector<uint32_t>& itemBin,
            const std::vector<uint32_t>& itemBlock,
            uint32_t numSlots, uint32_t spanBlocks,
            std::vector<uint32_t>& itemToLayer,
            std::vector<uint32_t>& layerMinBlock,
            std::vector<uint32_t>& layerMaxBlock);

        // Minimum-layer sequencing, same interface as sequenceLayers.
        //
        // A layer is a window of spanBlocks consecutive blocks with capacity
        // one per bin, so by Hall's condition (which for these convex
        // neighbourhoods collapses to block intervals) a multiset of window
        // starts admits all items iff every interval J gets at least
        // M(J) = max_bin (items of that bin inside J) windows overlapping it.
        // Those supports are runs of consecutive starts, so the covering
        // program is an interval program: sweeping the right endpoint and
        // filling each violated constraint at the latest position that can
        // serve it (the current block) is optimal by the standard exchange.
        // Items are then assigned per bin, leftmost admissible window first,
        // which is optimal for convex bipartite matching.
        //
        // Costs O(n*b + b^2) against the greedy's O(n*L), so it is the slow
        // path: sequencing() runs the greedy and only falls back here if that
        // overshoots the budget.
        static uint32_t sequenceLayersOptimal(
            const std::vector<uint32_t>& itemBin,
            const std::vector<uint32_t>& itemBlock,
            uint32_t numSlots, uint32_t numBlocks, uint32_t spanBlocks,
            std::vector<uint32_t>& itemToLayer,
            std::vector<uint32_t>& layerMinBlock,
            std::vector<uint32_t>& layerMaxBlock);

        // Runs sequenceLayers on the band start positions, then pads the
        // result out to the public layer budget and builds the layout.
        void sequencing(const std::vector<uint32_t>& start_pos_spacing);

        void init(
            uint32_t n, uint32_t nReceiver,
            sspmtParams ssParams, oc::block seed = oc::sysRandomSeed());

        // Offline phase: generate the GMW triples. Depends only on the public
        // parameters, so it can run at any point before run(); run() falls
        // back to generating them inline if it was skipped.
        Proto setup(Socket& chl);

        u32 getNumLayers() {return mNumLayers;};
        // Number of equality instances: all N slots of every public pair.
        u64 getLayoutSize() {return (u64)mNumLayers * mNumSlots;};
        // Slot -> item index (UINT32_MAX when the slot holds no item).
        const std::vector<uint32_t>& getSlotToItem() const {return mSlotToItem;};

        Proto run(
            const std::vector<oc::block> &Y,
            oc::BitVector &results,
            Socket &chl);

        void preprocess(
            const std::vector<oc::block> &Y);

        Proto recv_encoded_chunks(
            std::vector<std::vector<seal::Ciphertext>> &encoded_in_he,
            Socket &chl);

        Proto send_decoded_chunks(
            const std::vector<std::vector<seal::Ciphertext>> &encoded_in_he,
            Socket &chl);

        void encrypted_decode(
            const std::vector<std::vector<seal::Ciphertext>> &encoded_in_he,
            std::vector<seal::Ciphertext> &decoded_in_he,
            uint32_t layerBegin,
            uint32_t layerEnd);
    };

    class SspmtReceiver: public oc::TimerAdapter, public SspmtProfile
    {
        oc::PRNG mPrng;
        oc::block mRowMapSeed = oc::ZeroBlock;
        Modulus mModulus;
        uint32_t mEqualityBits = 0;
        uint64_t mNumSlots;
        shared_ptr<SEALContext> mContext;
        unique_ptr<Encryptor> mEncryptor;
        unique_ptr<BatchEncoder> mBatchEncoder;
        seal::SecretKey mSecretKey;
        opt::ReturnCodec mReturnCodec;
        std::string mReturnPayload;

        uint32_t mN, mNsender, mM, mW, mNumBatch;
        uint32_t mRowSlots, mNumBlocks;
        uint32_t mLayerBudget;

        uint64_t mIndicatorStr;

        PublicKey mPublicKey;
        std::string mGaloisKeyPayload;

        volePSI::Gmw mGmw;
        bool mSetupDone = false;
        uint64_t mOTeBatchSize = 1ull << 17;

        void initGmw();

    public:
        void init(
            uint32_t n, uint32_t nSender,
            sspmtParams ssParams, oc::block seed = oc::sysRandomSeed());

        // Offline phase; see SspmtSender::setup().
        Proto setup(Socket& chl);

        u32 getNumLayers() {return mLayerBudget;};
        u64 getLayoutSize() {return (u64)mLayerBudget * mNumSlots;};

        Proto run(
            const std::vector<oc::block> &X,
            oc::BitVector &results,
            Socket &chl);

        Proto send_encoded_chunks(
            const std::vector<oc::block> &X,
            Socket &chl);

        // Stores the packed returned ciphertexts in mReturnPayload.
        Proto recv_decoded_chunks(Socket &chl);
    };
}
