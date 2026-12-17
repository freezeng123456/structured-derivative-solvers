// clang++ -O3 -std=c++17 -mcpu=native -ffp-contract=off -Wall v7_evaluate.cpp -framework Accelerate -o v7_evaluate
#include "a1_dd_hybrid.hpp"

#include <cstdio>
#include <iomanip>
#include <iostream>
#include <string>
#include <sys/resource.h>
#include <time.h>

static double cpu_sec() {
    struct timespec t;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t);
    return t.tv_sec + 1.e-9 * t.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: v7_evaluate <hybrid|hybrid_provable|a1_only|a1_provable_only|residue> [notime]\n";
        return 1;
    }
    std::string mode(argv[1]);
    bool no_time = (argc > 2);

    Data x;
    std::cin >> x.n;
    x.alpha.resize(x.n);
    for (auto &a : x.alpha) std::cin >> a;
    for (auto p : {&x.b, &x.d, &x.u, &x.v}) {
        p->resize(x.n);
        for (auto &a : *p) {
            std::string tok;
            if (!(std::cin >> tok)) return 2;
            char *endp = nullptr;
            a = std::strtod(tok.c_str(), &endp);
            if (endp == tok.c_str()) return 2;
        }
    }

    try {
        auto run_once = [&]() -> v7::HybridOutput {
            if (mode == "hybrid") {
                return v7::solve_hybrid(x, false, true);
            } else if (mode == "hybrid_provable") {
                return v7::solve_hybrid(x, true, true);
            } else if (mode == "a1_only") {
                return v7::solve_hybrid(x, false, false);
            } else if (mode == "a1_provable_only") {
                return v7::solve_hybrid(x, true, false);
            } else if (mode == "residue") {
                Data xc = x;
                saddle(xc);
                residue::Plan plan(xc, true);
                Result y = plan.solve();
                v7::HybridOutput out;
                v7::DD logd(std::log(y.p));
                v7::DD acc(0.0);
                for (int i = 0; i < xc.n; ++i) {
                    v7::DD ti(xc.t[i]);
                    logd = logd + v7::dd_logfac(xc.alpha[i])
                           - v7::dd_log(ti) * v7::DD(double(xc.alpha[i]))
                           + ti * v7::DD(xc.b[i])
                           + ti * ti * v7::DD(0.5 * xc.d[i])
                           + acc * ti * v7::DD(xc.v[i]);
                    acc += ti * v7::DD(xc.u[i]);
                }
                out.log_val = logd;
                out.gb = std::move(y.gb);
                out.gd = std::move(y.gd);
                out.gu = std::move(y.gu);
                out.gv = std::move(y.gv);
                out.info.used_fast_path = false;
                out.info.reject_reason = "baseline_residue";
                return out;
            }
            throw std::invalid_argument("unknown mode: " + mode);
        };

        double t0 = cpu_sec();
        v7::HybridOutput out = run_once();
        double t1 = cpu_sec();

        std::cout << std::setprecision(17);
        std::cout << out.log_val.hi << " " << out.log_val.lo;
        for (double v : out.gb) std::cout << " " << v;
        for (double v : out.gd) std::cout << " " << v;
        for (double v : out.gu) std::cout << " " << v;
        for (double v : out.gv) std::cout << " " << v;
        std::cout << "\n";

        double avg = 0.0;
        if (!no_time) {
            double ts = cpu_sec(), elapsed = 0.0;
            int k = 0;
            do {
                volatile double sink = run_once().log_val.hi;
                (void)sink;
                elapsed = cpu_sec() - ts;
                ++k;
            } while (elapsed < 0.008 && k < 256);
            avg = elapsed / k;
        }
        struct rusage ru;
        getrusage(RUSAGE_SELF, &ru);
        std::cout << (t1 - t0) << " " << avg << " " << ru.ru_maxrss << " "
                  << (out.info.used_fast_path ? 1 : 0) << " "
                  << (out.info.reject_reason.empty() ? "PASS" : out.info.reject_reason) << " "
                  << out.info.U1 << " " << out.info.c1 << " " << out.info.c2 << " "
                  << out.info.B_partial << " " << out.info.B_provable << " "
                  << out.info.kH << " " << out.info.cr << " " << out.info.xi_iters << "\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 3;
    }
    return 0;
}
