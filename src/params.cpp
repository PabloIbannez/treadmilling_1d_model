#include "params.hpp"

#include <cstdlib>
#include <cstring>
#include <vector>

namespace {

// One entry per command-line option. Integers are read through a double so
// that 2.4e9 works for --steps.
struct Option {
    const char* name;
    double*   d = nullptr;
    int64_t*  i = nullptr;
    uint64_t* u = nullptr;
    std::string* s = nullptr;
    const char* help;
};

std::vector<Option> options(Params& p) {
    return {
        {"Ua",         &p.Ua,       nullptr,       nullptr, nullptr, "anchoring free energy, kT"},
        {"nuh_star",   &p.nuh_star, nullptr,       nullptr, nullptr, "hydrolysis rate / rho_plus"},
        {"dr",         &p.dr,       nullptr,       nullptr, nullptr, "faster replacement on the (+) half"},
        {"nur_ratio",  &p.nur_ratio, nullptr,      nullptr, nullptr, "nu_r / nu_h"},
        {"Ub0",        &p.Ub0,      nullptr,       nullptr, nullptr, "GTP bond energy"},
        {"dUh",        &p.dUh,      nullptr,       nullptr, nullptr, "GTP -> GDP weakening"},
        {"dU",         &p.dU,       nullptr,       nullptr, nullptr, "length-term amplitude"},
        {"No",         &p.No,       nullptr,       nullptr, nullptr, "length-term crossover"},
        {"dN",         &p.dN,       nullptr,       nullptr, nullptr, "length-term width"},
        {"rho_plus",   &p.rho_plus, nullptr,       nullptr, nullptr, "bulk density"},
        {"Lp",         nullptr,     &p.Lp,         nullptr, nullptr, "polymer array length"},
        {"steps",      nullptr,     &p.steps,      nullptr, nullptr, "MC steps"},
        {"sample",     nullptr,     &p.sample,     nullptr, nullptr, "measure every n steps"},
        {"equil",      &p.equil,    nullptr,       nullptr, nullptr, "transient fraction"},
        {"init_len",   nullptr,     &p.init_len,   nullptr, nullptr, "initial monomers"},
        {"seed",       nullptr,     nullptr,       &p.seed, nullptr, "RNG seed"},
        {"rep",        nullptr,     nullptr,       &p.rep,  nullptr, "replica (RNG stream)"},
        {"snap_every", nullptr,     &p.snap_every, nullptr, nullptr, "snapshot every n steps, 0 = off"},
        {"snap_max",   nullptr,     &p.snap_max,   nullptr, nullptr, "maximum number of snapshots"},
        {"out",        nullptr,     nullptr,       nullptr, &p.out,  "output directory"},
    };
}

[[noreturn]] void usage(const char* prog, Params& p, int code) {
    std::FILE* fp = code ? stderr : stdout;
    std::fprintf(fp, "usage: %s [--name value ...]\n\n", prog);
    for (const Option& o : options(p)) {
        std::fprintf(fp, "  --%-11s %s", o.name, o.help);
        if (o.d) std::fprintf(fp, " [%g]\n", *o.d);
        if (o.i) std::fprintf(fp, " [%lld]\n", (long long)*o.i);
        if (o.u) std::fprintf(fp, " [%llu]\n", (unsigned long long)*o.u);
        if (o.s) std::fprintf(fp, " [%s]\n", o.s->c_str());
    }
    std::exit(code);
}

}  // namespace

void parse_args(int argc, char** argv, Params& p) {
    std::vector<Option> opts = options(p);
    for (int a = 1; a < argc; ++a) {
        const char* arg = argv[a];
        if (!std::strcmp(arg, "-h") || !std::strcmp(arg, "--help")) usage(argv[0], p, 0);
        if (std::strncmp(arg, "--", 2) != 0 || a + 1 >= argc) usage(argv[0], p, 1);
        const char* val = argv[++a];

        bool found = false;
        for (const Option& o : opts) {
            if (std::strcmp(arg + 2, o.name) != 0) continue;
            char* end = nullptr;
            if (o.s) {
                *o.s = val;
            } else {
                const double x = std::strtod(val, &end);
                if (end == val || *end != '\0') {
                    std::fprintf(stderr, "bad value for %s: %s\n", arg, val);
                    std::exit(1);
                }
                if (o.d) *o.d = x;
                if (o.i) *o.i = static_cast<int64_t>(x);
                if (o.u) *o.u = static_cast<uint64_t>(x);
            }
            found = true;
            break;
        }
        if (!found) {
            std::fprintf(stderr, "unknown option %s\n", arg);
            usage(argv[0], p, 1);
        }
    }

    if (p.sample < 1 ||
        p.init_len < 2 || p.init_len + 2 > p.Lp) {
        std::fprintf(stderr, "inconsistent parameters (need sample >= 1 "
                             "and 2 <= init_len <= Lp - 2)\n");
        std::exit(1);
    }
}

void write_params(std::FILE* fp, const Params& p_in) {
    Params p = p_in;   // options() wants a mutable reference
    for (const Option& o : options(p)) {
        if (o.d) std::fprintf(fp, "%s = %.10g\n", o.name, *o.d);
        if (o.i) std::fprintf(fp, "%s = %lld\n", o.name, (long long)*o.i);
        if (o.u) std::fprintf(fp, "%s = %llu\n", o.name, (unsigned long long)*o.u);
        if (o.s) std::fprintf(fp, "%s = %s\n", o.name, o.s->c_str());
    }
}
