// =============================================================================
//  1D lattice model of FtsZ treadmilling — reservoir baths.
//
//      surface: fixed density rho_plus*e^Ua        bulk: fixed density rho_plus
//                       │                                │
//                     (-)end ═════ pol[0 .. Lp-1] ═════ (+)end
//
//  Both baths are so large that their densities never change, so only the
//  filament is simulated. The whole Monte Carlo loop is in main() below. The
//  state is in system.hpp, the measurements and every output file in
//  measure.hpp.
//
//  One MC step = one attempt at each end, in random order, then one
//  hydrolysis / replacement trial per bond. At each end, with probability 1/2
//  a monomer from the bath tries to bind (it is on the site next to the end
//  with probability rho), and otherwise the terminal monomer tries to leave
//  (accepted with exp(-U_b)). These are the rates per step of the
//  well-mixed-bath model (model_1d_implicit, in the git history), in the limit of infinitely
//  large baths and infinitely fast membrane exchange.
// =============================================================================
#include <algorithm>
#include <chrono>
#include <cstdio>

#include "measure.hpp"
#include "params.hpp"
#include "rng.hpp"
#include "system.hpp"

static double wall_clock() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

int main(int argc, char** argv) {
    Params p;
    parse_args(argc, argv, p);

    Pcg32 rng(p.seed, p.rep);
    System s(p);
    Measurements meas(s, wall_clock());

    std::fprintf(stderr, "Ua = %g, nuh* = %g: rho_plus = %g, rho_minus = %g\n",
                 p.Ua, p.nuh_star, p.rho_plus, s.rho_minus);

    const int64_t report_every = std::max<int64_t>(1, p.steps / 20);

    for (int64_t step = 0; step < p.steps; ++step) {

        // =====================================================================
        //  MOVES: one attempt at each end, in random order
        // =====================================================================
        const bool minus_first = (rng.uniform() < 0.5);
        for (int e = 0; e < 2; ++e) {
            const bool minus_end = (e == 0) == minus_first;
            const bool bind      = (rng.uniform() < 0.5);

            if (minus_end) {
                if (bind) {
                    // a surface monomer next to the (-) end? POLYMERIZE
                    if (rng.uniform() >= s.rho_minus) continue;
                    --s.x_minus;
                    s.bond[s.x_minus] = GTP;
                    ++s.n_poly_minus;
                    s.recentre_if_needed();
                } else {
                    // the terminal monomer leaves: DEPOLYMERIZE
                    if (s.nbonds() < 1) continue;
                    if (rng.uniform() >= s.depol_prob(s.bond[s.x_minus], true)) continue;
                    ++s.x_minus;
                    ++s.n_depoly_minus;
                }
            } else {
                if (bind) {
                    if (rng.uniform() >= p.rho_plus) continue;
                    s.bond[s.x_plus] = GTP;
                    ++s.x_plus;
                    ++s.n_poly_plus;
                    s.recentre_if_needed();
                } else {
                    if (s.nbonds() < 1) continue;
                    if (rng.uniform() >= s.depol_prob(s.bond[s.x_plus - 1], false)) continue;
                    --s.x_plus;
                    ++s.n_depoly_plus;
                }
            }
        }

        // =====================================================================
        //  GTP HYDROLYSIS AND NUCLEOTIDE REPLACEMENT
        //  Independent Poisson processes on every bond. Free monomers always
        //  carry GTP. With nu_r = 3 nu_h the interior settles at 75% GTP.
        // =====================================================================
        if (s.nu_h > 0.0) {
            // bond i sits between sites i and i+1; with dr > 0 replacement is faster on
            // the (+) half, the loose end whose nucleotide pockets fluctuate more freely
            const double centre = 0.5 * double(s.x_minus + s.x_plus);
            for (int64_t i = s.x_minus; i < s.x_plus; ++i) {
                uint8_t& b = s.bond[i];
                if (b == GTP) { if (rng.uniform() < s.nu_h) b = GDP; continue; }
                const double nu_r = (p.dr == 0.0)
                    ? s.nu_r
                    : s.nu_r * (1.0 + p.dr * std::tanh(double(i) + 0.5 - centre));
                if (rng.uniform() < nu_r) b = GTP;
            }
        }

        // =====================================================================
        //  MEASUREMENTS
        // =====================================================================
        if (step % p.sample == 0) meas.sample(step, s);
        if (p.snap_every > 0 && step % p.snap_every == 0) meas.snapshot(step, s);
        if ((step + 1) % report_every == 0) {
            meas.report(step + 1, s, wall_clock(), false);
            std::fprintf(stderr, "  %3.0f%%  nbonds = %lld\n",
                         100.0 * double(step + 1) / double(p.steps), (long long)s.nbonds());
        }
    }

    meas.report(p.steps, s, wall_clock(), true);
    return 0;
}
