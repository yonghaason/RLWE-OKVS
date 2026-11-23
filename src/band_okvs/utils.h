// Adapted from google/private-membership, research/okvs/bandokvs.
// Distributed under the Apache License 2.0.
#ifndef BANDOKVS_UTILS_H_
#define BANDOKVS_UTILS_H_

#include <chrono>
#include <iostream>

namespace band_okvs {

void StartTimer();

void EndTimer();

std::chrono::duration<double> GetElapsedTime();

void PrintElapsedTime();

}

#endif
