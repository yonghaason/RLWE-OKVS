// Adapted from the GMW implementation in https://github.com/ladnir/volepsi.
#pragma once

#include "Defines.h"
#include <vector>
#include <libOTe/TwoChooseOne/Silent/SilentOtExtSender.h>
#include <libOTe/TwoChooseOne/Silent/SilentOtExtReceiver.h>

namespace volePSI
{
    class SilentTripleGen : public oc::TimerAdapter
    {
    public:
        bool mHasBase = false;
        u64 mN, mBatchSize, mNumPer;

        // One silent-OT instance with stationary noise serves every batch.
        // Each batch produces mNumPer + mReserved correlations; the last
        // baseVoleCount of them are never used as triples and become the base
        // VOLE correlation of the next batch (bootstrapping), so only the
        // first batch needs base correlations from the network.
        u64 mReserved = 0;
        Mode mMode;
        oc::PRNG mPrng;

        std::unique_ptr<oc::SilentOtExtSender[]> mBackingSenderOT;
        std::unique_ptr<oc::SilentOtExtReceiver[]> mBackingRecverOT;

        span<oc::SilentOtExtSender> mSenderOT;
        span<oc::SilentOtExtReceiver> mRecverOT;

        void init(u64 n, u64 batchSize, u64 numThreads, Mode mode, block seed);

        Proto expand(coproto::Socket& chl);

        bool hasBaseOts()  { return mHasBase; }

        Proto generateBaseCors(oc::PRNG& prng, coproto::Socket& chl);

        span<block> mMult, mAdd;
        std::vector<block> mAVec, mBVec, mDVec;
        oc::BitVector mCBitVec;

        // Base VOLE correlation carried from one batch to the next.
        std::vector<block> mBaseBNext, mBaseANext;
        oc::BitVector mBaseCNext;
    };
}
