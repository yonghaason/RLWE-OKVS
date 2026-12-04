#pragma once
#include "coproto/coproto.h"

#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace rlweOkvs {

// Opt-in, local benchmark observations. Nothing here changes the transcript.
// Each stage is an endpoint wall-clock interval and can include network waits.
class SspmtProfile {
    using Clock = std::chrono::steady_clock;
    struct Stage {
        std::string name;
        double ms;
        uint64_t sent, received;
    };
    coproto::Socket* profileSocket_ = nullptr;
    Clock::time_point profileLast_;
    uint64_t profileSent_ = 0, profileReceived_ = 0;
    std::vector<Stage> profileStages_;

public:
    void profileBegin(coproto::Socket& socket) {
        profileSocket_ = &socket;
        profileStages_.clear();
        profileSent_ = socket.bytesSent();
        profileReceived_ = socket.bytesReceived();
        profileLast_ = Clock::now();
    }

    void profileMark(const char* name) {
        if (!profileSocket_) return;
        const auto now = Clock::now();
        const uint64_t sent = profileSocket_->bytesSent();
        const uint64_t received = profileSocket_->bytesReceived();
        profileStages_.push_back({name,
            std::chrono::duration<double, std::milli>(now - profileLast_).count(),
            sent - profileSent_, received - profileReceived_});
        profileLast_ = now;
        profileSent_ = sent;
        profileReceived_ = received;
    }

    double profileTotalMs() const {
        double total = 0;
        for (const auto& stage : profileStages_) total += stage.ms;
        return total;
    }

    double profileOfflineMs() const {
        double total = 0;
        for (const auto& stage : profileStages_) {
            total += stage.ms;
            if (stage.name == "gmw_triples") break;
        }
        return total;
    }

    void profilePrint(const std::string& role) const {
        for (const auto& stage : profileStages_) {
            std::cout << std::setprecision(9)
                      << "SSPMT_STAGE role=" << role << " name=" << stage.name
                      << " ms=" << stage.ms << " sent_bytes=" << stage.sent
                      << " recv_bytes=" << stage.received << '\n';
        }
    }
};

} // namespace rlweOkvs
