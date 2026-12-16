// Adapted from the GMW implementation in https://github.com/ladnir/volepsi.
#include "SilentTripleGen.h"
#include <cstdlib>
#include <cstring>
#include "cryptoTools/Network/IOService.h"
#include "cryptoTools/Network/Session.h"

#include "libOTe/Base/BaseOT.h"

#include "libOTe/TwoChooseOne/Iknp/IknpOtExtReceiver.h"
#include "libOTe/TwoChooseOne/Iknp/IknpOtExtSender.h"

using namespace oc;

namespace
{
	// Benchmark hook: the environment variable SSPMT_MULTTYPE=Tungsten selects
	// the Tungsten code for silent OT. Any other value keeps the libOTe default.
	MultType benchMultType()
	{
		const char* s = std::getenv("SSPMT_MULTTYPE");
		if (s && std::strcmp(s, "Tungsten") == 0) return MultType::Tungsten;
		return DefaultMultType;
	}
}

namespace volePSI
{
	void SilentTripleGen::init(u64 n, u64 batchSize, u64 numThreads, Mode mode, block seed)
	{
		mBatchSize = batchSize;
		mMode = mode;
		mPrng.SetSeed(seed);

		if (mode & Mode::Sender)
		{
			mBackingSenderOT.reset(new oc::SilentOtExtSender[1]);
			mSenderOT = span<oc::SilentOtExtSender>(mBackingSenderOT.get(), 1);
		}

		if (mode & Mode::Receiver)
		{
			mBackingRecverOT.reset(new oc::SilentOtExtReceiver[1]);
			mRecverOT = span<oc::SilentOtExtReceiver>(mBackingRecverOT.get(), 1);
		}

		// Stationary noise: the PPRF base OTs are set once and reused by
		// every batch. Each silent-OT call still produces exactly mBatchSize
		// correlations (a power of two keeps the fast encoder path); the last
		// mReserved of them are withheld as the next batch's base VOLE.
		auto noise = SdNoiseDistribution::Stationary;
		auto sectype = SilentSecType::SemiHonest;

		u64 voleCount = 0;
		for (u64 i = 0; i < mSenderOT.size(); i++)
		{
			mSenderOT[i].configure(mBatchSize, 2, numThreads, sectype, noise, benchMultType());
			voleCount = mSenderOT[i].baseCount().mBaseVoleCount;
		}
		for (u64 i = 0; i < mRecverOT.size(); i++)
		{
			mRecverOT[i].configure(mBatchSize, 2, numThreads, sectype, noise, benchMultType());
			voleCount = mRecverOT[i].baseCount().mBaseVoleCount;
		}

		mReserved = oc::roundUpTo(voleCount, 128);
		if (mBatchSize % 128 || mBatchSize < 2 * mReserved)
			throw std::runtime_error("SilentTripleGen: batch size too small for bootstrapping");

		mNumPer = mBatchSize - mReserved;
		u64 numBatchs = oc::divCeil(n, mNumPer);
		mN = numBatchs * mNumPer;
	}

	Proto SilentTripleGen::generateBaseCors(oc::PRNG& prng, coproto::Socket& chl) {
		if (mMode == Mode::Receiver) {
			u64 length = 0;
			for (u64 i = 0; i < mRecverOT.size(); i++) {

				auto count = mRecverOT[i].baseCount();
				length += count.mBaseOtCount + count.mBaseVoleCount;
			}

			BitVector globChoice(length);
			globChoice.randomize(prng);
			// The PPRF base-OT choice bits encode noise positions and must
			// lie inside the PPRF domain, so take them from the generator.
			for (u64 i = 0, pos = 0; i < mRecverOT.size(); i++) {
				auto count = mRecverOT[i].baseCount();
				auto c = mRecverOT[i].sampleBaseChoiceBits(prng);
				for (u64 k = 0; k < c.size(); ++k)
					globChoice[pos + k] = c[k];
				pos += count.mBaseOtCount + count.mBaseVoleCount;
			}
			AlignedUnVector<block> globMsg(length);

			oc::SoftSpokenMalOtReceiver mOtExtRecver;
			mOtExtRecver.init(2, false);
			auto baseCount = mOtExtRecver.baseOtCount();
			DefaultBaseOT base;
			std::vector<std::array<block, 2>> baseMsg(baseCount);
			co_await base.send(baseMsg, prng, chl);
			mOtExtRecver.setBaseOts(baseMsg);

			co_await mOtExtRecver.receive(globChoice, globMsg, prng, chl);

			auto choiceIter = globChoice.data();
			auto msgIter = globMsg.begin();
			for (u64 i = 0; i < mRecverOT.size(); i++) {
				auto count = mRecverOT[i].baseCount();
				auto otCount = count.mBaseOtCount;
				auto voleCount = count.mBaseVoleCount;
				auto totalCount = otCount + voleCount;

				BitVector choice(globChoice.data(), otCount, i*totalCount);
				BitVector baseC(globChoice.data(), voleCount, i*totalCount + otCount);
				std::span<block> msg{ &*msgIter, otCount};
				msgIter += otCount;
				std::span<block> baseA{ &*msgIter, voleCount};
				msgIter += voleCount;

				mOtExtRecver.mBase.mAesMgr.useAES(msg.size()).hashBlocks(msg, msg);
				mRecverOT[i].setBaseCors(msg, choice, baseA, baseC);
			}
		}
		else {
			block delta = prng.get();
			u64 length = 0;
			for (u64 i = 0; i < mSenderOT.size(); i++) {

				auto count = mSenderOT[i].baseCount();
				length += count.mBaseOtCount + count.mBaseVoleCount;
			}

			auto globMsg = AlignedUnVector<std::array<block, 2>>(length);
			BitVector choice;
			choice.append((u8*)&delta, 128);

			oc::SoftSpokenMalOtSender mOtExtSender;
			mOtExtSender.init(2, false);
			auto baseCount = mOtExtSender.baseOtCount();
			DefaultBaseOT base;
			std::vector<block> baseMsg(baseCount);
			co_await base.receive(choice, baseMsg, prng, chl);
			mOtExtSender.setBaseOts(baseMsg, choice);

			co_await mOtExtSender.send(globMsg, prng, chl);

			auto msgIter = globMsg.begin();
			for (u64 i = 0; i < mSenderOT.size(); i++) {

				auto count = mSenderOT[i].baseCount();
				auto otCount = count.mBaseOtCount;
				auto voleCount = count.mBaseVoleCount;

				std::span<std::array<block, 2>> msg{ &*msgIter, otCount};
				msgIter += otCount;
				std::vector<block> baseB(voleCount);
			    std::transform(msgIter, msgIter + voleCount, baseB.begin(),
                   [](const std::array<block,2>& a){ return a[0]; });
				msgIter += voleCount;

				auto hasher = mOtExtSender.mBase.mAesMgr.useAES(msg.size());
				for (auto& m : msg)
					hasher.hashBlocks(m, m);

				mSenderOT[i].setBaseCors(msg, baseB, delta);
			}
		}
		mHasBase = true;
	}

#ifndef ENABLE_SSE

	inline block _mm_shuffle_epi8(const block& a, const block& b)
	{
		block ret;
		for (u64 i = 0; i < 16; ++i)
		{
			u8 bb = b.get<u8>()[i];
			if (bb & 128)
				ret.set<u8>(i, 0);
			else
			{
				u8 idx = bb & 15;
				ret.set<u8>(i, idx);
			}
		}

		return ret;
	}

	inline block _mm_slli_epi16(const block& a, int imm)
	{
		block ret;
		for (u64 i = 0; i < 8; ++i)
		{
			ret.set<u16>(i, a.get<u16>(i) << imm);
		}

		return ret;
	}

	inline int _mm_movemask_epi8(const block& a)
	{
		int ret = 0;
		for (u64 i = 0; i < 16; ++i)
		{
			ret |= int(a.get<u8>()[i] >> 7) << i;
		}

		return ret;
	}

#endif

	Proto SilentTripleGen::expand(coproto::Socket& chl)
	{
		auto aIter16 = (u16*)nullptr;
		auto bIter16 = (u16*)nullptr;
		auto aIter = oc::BitIterator{};
		auto bIter = oc::BitIterator{};
		auto j = u64{};
		auto sendMsg = std::vector<std::array<block, 2>>{};
		auto recvMsg = std::vector<block>{};
		auto recvOtChoiceBits = oc::BitVector{};
		auto shuffle = std::array<block, 16>{};

		memset(shuffle.data(), 1 << 7, sizeof(*shuffle.data()) * shuffle.size());
		for (u64 i = 0; i < 16; ++i)
			shuffle[i].set<u8>(i, 0);

		setTimePoint("SilentTripleGen::expand begin");
		if (mSenderOT.size())
		{
			mAVec.resize(mN / 128);
			mBVec.resize(mN / 128);
			mMult = mAVec;
			mAdd = mBVec;

			aIter16 = (u16*)mAVec.data();
			bIter16 = (u16*)mBVec.data();
			aIter = oc::BitIterator((u8*)mAVec.data(), 0);
			bIter = oc::BitIterator((u8*)mBVec.data(), 0);

			assert(mNumPer % 16 == 0);
			sendMsg.resize(mNumPer + mReserved);
			for (j = 0; j < mN / mNumPer; ++j)
			{
				auto& ot = mSenderOT[0];
				const u64 voleNum = ot.baseCount().mBaseVoleCount;
				if (j != 0)
				{
					// Bootstrap: the PPRF state is stationary, only the
					// base VOLE is refreshed from the previous batch.
					ot.setBaseCors({}, mBaseBNext, *ot.mDelta);
				}
				co_await(ot.silentSend(sendMsg, mPrng, chl));
				mBaseBNext.assign(ot.mB.end() - voleNum, ot.mB.end());

				for (u64 i = 0; i < mNumPer; i += 16)
				{

					block a00 = _mm_shuffle_epi8(sendMsg[i + 0][0], shuffle[0]);
					block a01 = _mm_shuffle_epi8(sendMsg[i + 1][0], shuffle[1]);
					block a02 = _mm_shuffle_epi8(sendMsg[i + 2][0], shuffle[2]);
					block a03 = _mm_shuffle_epi8(sendMsg[i + 3][0], shuffle[3]);
					block a04 = _mm_shuffle_epi8(sendMsg[i + 4][0], shuffle[4]);
					block a05 = _mm_shuffle_epi8(sendMsg[i + 5][0], shuffle[5]);
					block a06 = _mm_shuffle_epi8(sendMsg[i + 6][0], shuffle[6]);
					block a07 = _mm_shuffle_epi8(sendMsg[i + 7][0], shuffle[7]);
					block a08 = _mm_shuffle_epi8(sendMsg[i + 8][0], shuffle[8]);
					block a09 = _mm_shuffle_epi8(sendMsg[i + 9][0], shuffle[9]);
					block a10 = _mm_shuffle_epi8(sendMsg[i + 10][0], shuffle[10]);
					block a11 = _mm_shuffle_epi8(sendMsg[i + 11][0], shuffle[11]);
					block a12 = _mm_shuffle_epi8(sendMsg[i + 12][0], shuffle[12]);
					block a13 = _mm_shuffle_epi8(sendMsg[i + 13][0], shuffle[13]);
					block a14 = _mm_shuffle_epi8(sendMsg[i + 14][0], shuffle[14]);
					block a15 = _mm_shuffle_epi8(sendMsg[i + 15][0], shuffle[15]);

					block b00 = _mm_shuffle_epi8(sendMsg[i + 0][1], shuffle[0]);
					block b01 = _mm_shuffle_epi8(sendMsg[i + 1][1], shuffle[1]);
					block b02 = _mm_shuffle_epi8(sendMsg[i + 2][1], shuffle[2]);
					block b03 = _mm_shuffle_epi8(sendMsg[i + 3][1], shuffle[3]);
					block b04 = _mm_shuffle_epi8(sendMsg[i + 4][1], shuffle[4]);
					block b05 = _mm_shuffle_epi8(sendMsg[i + 5][1], shuffle[5]);
					block b06 = _mm_shuffle_epi8(sendMsg[i + 6][1], shuffle[6]);
					block b07 = _mm_shuffle_epi8(sendMsg[i + 7][1], shuffle[7]);
					block b08 = _mm_shuffle_epi8(sendMsg[i + 8][1], shuffle[8]);
					block b09 = _mm_shuffle_epi8(sendMsg[i + 9][1], shuffle[9]);
					block b10 = _mm_shuffle_epi8(sendMsg[i + 10][1], shuffle[10]);
					block b11 = _mm_shuffle_epi8(sendMsg[i + 11][1], shuffle[11]);
					block b12 = _mm_shuffle_epi8(sendMsg[i + 12][1], shuffle[12]);
					block b13 = _mm_shuffle_epi8(sendMsg[i + 13][1], shuffle[13]);
					block b14 = _mm_shuffle_epi8(sendMsg[i + 14][1], shuffle[14]);
					block b15 = _mm_shuffle_epi8(sendMsg[i + 15][1], shuffle[15]);

					a00 = a00 ^ a08;
					a01 = a01 ^ a09;
					a02 = a02 ^ a10;
					a03 = a03 ^ a11;
					a04 = a04 ^ a12;
					a05 = a05 ^ a13;
					a06 = a06 ^ a14;
					a07 = a07 ^ a15;

					b00 = b00 ^ b08;
					b01 = b01 ^ b09;
					b02 = b02 ^ b10;
					b03 = b03 ^ b11;
					b04 = b04 ^ b12;
					b05 = b05 ^ b13;
					b06 = b06 ^ b14;
					b07 = b07 ^ b15;

					a00 = a00 ^ a04;
					a01 = a01 ^ a05;
					a02 = a02 ^ a06;
					a03 = a03 ^ a07;

					b00 = b00 ^ b04;
					b01 = b01 ^ b05;
					b02 = b02 ^ b06;
					b03 = b03 ^ b07;

					a00 = a00 ^ a02;
					a01 = a01 ^ a03;

					b00 = b00 ^ b02;
					b01 = b01 ^ b03;

					a00 = a00 ^ a01;
					b00 = b00 ^ b01;

					a00 = _mm_slli_epi16(a00, 7);
					b00 = _mm_slli_epi16(b00, 7);

					u16 ap = _mm_movemask_epi8(a00);
					u16 bp = _mm_movemask_epi8(b00);

					*aIter16++ = ap ^ bp;
					*bIter16++ = ap;

				}

			}

			sendMsg = {};
		}
		else
		{
			mDVec.resize(mN / 128);
			mCBitVec.resize(0);
			mCBitVec.reserve(mN);
			mAdd = mDVec;
			mMult = span<block>((block*)mCBitVec.data(), mAdd.size());
			recvMsg.resize(mNumPer + mReserved);
			recvOtChoiceBits.resize(mNumPer + mReserved);
			aIter = oc::BitIterator((u8*)mAdd.data(), 0);
			aIter16 = (u16*)mAdd.data();

			for (j = 0; j < mN / mNumPer; ++j)
			{
				auto& ot = mRecverOT[0];
				const u64 voleNum = ot.baseCount().mBaseVoleCount;
				if (j != 0)
				{
					ot.setBaseCors({}, {}, mBaseANext, mBaseCNext);
				}
				co_await(ot.silentReceive(recvOtChoiceBits, recvMsg, mPrng, chl));

				mBaseANext.assign(ot.mA.end() - voleNum, ot.mA.end());
				mBaseCNext.resize(0);
				mBaseCNext.append(recvOtChoiceBits.data(), voleNum, mNumPer + mReserved - voleNum);

				mCBitVec.append(recvOtChoiceBits.data(), mNumPer);

				for (u64 i = 0; i < mNumPer; i += 16)
				{

					block a00 = _mm_shuffle_epi8(recvMsg[i + 0], shuffle[0]);
					block a01 = _mm_shuffle_epi8(recvMsg[i + 1], shuffle[1]);
					block a02 = _mm_shuffle_epi8(recvMsg[i + 2], shuffle[2]);
					block a03 = _mm_shuffle_epi8(recvMsg[i + 3], shuffle[3]);
					block a04 = _mm_shuffle_epi8(recvMsg[i + 4], shuffle[4]);
					block a05 = _mm_shuffle_epi8(recvMsg[i + 5], shuffle[5]);
					block a06 = _mm_shuffle_epi8(recvMsg[i + 6], shuffle[6]);
					block a07 = _mm_shuffle_epi8(recvMsg[i + 7], shuffle[7]);
					block a08 = _mm_shuffle_epi8(recvMsg[i + 8], shuffle[8]);
					block a09 = _mm_shuffle_epi8(recvMsg[i + 9], shuffle[9]);
					block a10 = _mm_shuffle_epi8(recvMsg[i + 10], shuffle[10]);
					block a11 = _mm_shuffle_epi8(recvMsg[i + 11], shuffle[11]);
					block a12 = _mm_shuffle_epi8(recvMsg[i + 12], shuffle[12]);
					block a13 = _mm_shuffle_epi8(recvMsg[i + 13], shuffle[13]);
					block a14 = _mm_shuffle_epi8(recvMsg[i + 14], shuffle[14]);
					block a15 = _mm_shuffle_epi8(recvMsg[i + 15], shuffle[15]);

					a00 = a00 ^ a08;
					a01 = a01 ^ a09;
					a02 = a02 ^ a10;
					a03 = a03 ^ a11;
					a04 = a04 ^ a12;
					a05 = a05 ^ a13;
					a06 = a06 ^ a14;
					a07 = a07 ^ a15;

					a00 = a00 ^ a04;
					a01 = a01 ^ a05;
					a02 = a02 ^ a06;
					a03 = a03 ^ a07;

					a00 = a00 ^ a02;
					a01 = a01 ^ a03;

					a00 = a00 ^ a01;

					a00 = _mm_slli_epi16(a00, 7);

					u16 ap = _mm_movemask_epi8(a00);

					*aIter16++ = ap;
				}
			}
		}

		mHasBase = false;
		setTimePoint("SilentTripleGen::expand end");
	}
}
