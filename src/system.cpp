#include "system.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>

System::System(const Params& p_in) : p(p_in) {
    rho_minus = p.rho_plus * std::exp(p.Ua);
    nu_h = p.nuh_star * p.rho_plus;
    nu_r = p.nur_ratio * nu_h;  // the paper's choice is 3, 75% GTP deep inside

    // Filament of init_len monomers in the middle of pol, all bonds GTP.
    bond.assign(static_cast<size_t>(p.Lp), GTP);
    x_minus = (p.Lp - p.init_len) / 2;
    x_plus  = x_minus + p.init_len - 1;

    // The densities are used as probabilities (the chance that the site next to
    // an end holds a monomer), so neither may exceed 1. With rho_plus = 0.005
    // that caps Ua at about 5.3.
    if (rho_minus > 1.0 || p.rho_plus > 1.0) {
        std::fprintf(stderr, "rho_minus = rho_plus * exp(Ua) = %g exceeds one monomer "
                             "per site; lower rho_plus or Ua\n", rho_minus);
        std::exit(1);
    }
}

void System::recentre_if_needed() {
    if (x_minus > 0 && x_plus < p.Lp - 1) return;

    const int64_t n = x_plus - x_minus + 1;
    if (n + 2 > p.Lp) {
        std::fprintf(stderr, "filament of %lld monomers does not fit in pol; "
                             "increase --Lp\n", (long long)n);
        std::exit(2);
    }
    const int64_t new_minus = (p.Lp - n) / 2;
    std::memmove(&bond[new_minus], &bond[x_minus], static_cast<size_t>(n - 1));
    const int64_t shift = new_minus - x_minus;
    x_minus += shift;
    x_plus  += shift;
    offset  -= shift;
    ++n_recentre;
}
