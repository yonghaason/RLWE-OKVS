# ssPMT from Ring-LWE

An implementation of the relaxed secret-shared private membership test
(ssPMT) that decodes the RSB-OKVS homomorphically under RLWE-based
encryption, together with four private set operations derived from it: PSU,
PSI-Cardinality, PSI-Sum, and PSI-Threshold.

### Getting the source

This anonymized repository does not support `git clone`. Download the
repository archive from the landing page and extract it. No submodules are
needed: the build script below fetches the dependencies at pinned versions.

### Build

Build from the repository root on Linux x86-64 with AVX-512F/DQ/VL, a C++20
compiler, CMake 3.24 or newer, Make, Git, Python 3, and Autotools.

```bash
./scripts/build.sh all
```

The script fetches and builds SEAL, libOTe, and xxHash. It generates
`build/prime/run` for set sizes 2¹⁶, 2¹⁸, and 2²⁰, and `build/crt32/run`
for 2²². The runner selects the executable and the Table 2 parameters from
the set size. [Parameter definitions](src/rlwe-okvs/parameters.cpp)

### Running Benchmark

| Index | Protocol | `--protocol` |
|---|---|---|
| 1 | ssPMT | `sspmt` |
| 2 | PSU | `psu` |
| 3 | PSI-Cardinality | `psi-card` |
| 4 | PSI-Sum | `psi-sum` |
| 5 | PSI-Threshold | `psi-threshold` |

Run one process per party with the same protocol and set size. For example,
to benchmark PSU with `n = 2^20` on one machine, start the sender in one
terminal, then the receiver in another.

```bash
# Terminal 1
python3 run.py --protocol psu --logn 20 --role sender

# Terminal 2
python3 run.py --protocol psu --logn 20 --role receiver
```

- `--logn` accepts 16, 18, 20, or 22. Add `--params-only` to print the
  effective parameters, including the number of output ciphertexts
  (`public_outputs`), without opening a connection.
- PSI-Threshold runs with intersection size and threshold `n/2`.
- `--address` defaults to `127.0.0.1:12121`. On two machines, pass the
  sender's reachable address and port to both processes.
- The paper runs both parties on one machine and shapes the loopback
  traffic with the Linux `tc` command: 10 Gbps with 0.1 ms latency, and
  1 Gbps, 100 Mbps, and 10 Mbps with 80 ms latency. Configure the link in
  the same way before running to reproduce these settings.

Each endpoint prints its offline and online timings and communication
counters. Add the bytes sent by the two endpoints to obtain the total application-level traffic.
