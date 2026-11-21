#pragma once
// -----------------------------------------------------------------------------
//  The state, and the few operations on it that are not physics: setting it
//  up, the bond energy, and re-centring the filament. The dynamics are in
//  main.cpp.
//
//  The two baths are reservoirs at fixed density, so they have no state. pol
//  holds the bonded monomers; they are contiguous, so the two end indices
//  describe them, plus the nucleotide of every bond.
// -----------------------------------------------------------------------------
#include <cmath>
#include <cstdint>
#include <vector>

#include "params.hpp"

enum Nucleotide : uint8_t { GTP = 0, GDP = 1 };

struct System {
    explicit System(const Params& p);

    const Params p;

    // --- derived constants ---------------------------------------------------
    double rho_minus;   // surface density, rho_plus * exp(Ua)
    double nu_h, nu_r;  // hydrolysis and replacement, per bond and step

    // --- state ---------------------------------------------------------------
    std::vector<uint8_t> bond;        // bond[i]: nucleotide of the bond between
                                      // pol sites i and i+1, x_minus <= i < x_plus
    int64_t x_minus, x_plus;          // pol indices of the two terminal monomers
    int64_t offset = 0;               // lab position = pol index + offset

    // --- event counters, cumulative -----------------------------------------
    int64_t n_poly_minus = 0, n_depoly_minus = 0;
    int64_t n_poly_plus  = 0, n_depoly_plus  = 0;
    int64_t n_recentre = 0;

    int64_t nbonds() const { return x_plus - x_minus; }

    // Acceptance of a depolymerization attempt, exp(-U_b), with
    //   U_b = Ub0 [- dUh if the terminal bond is GDP] [- Ua at the (-) end]
    //             - dU tanh((nbonds - No)/dN)
    // The -Ua is the step between a bonded monomer and a surface one: the
    // latter already sits Ua lower, so it gains less by binding.
    double depol_prob(uint8_t nuc, bool minus_end) const {
        double Ub = p.Ub0 - p.dU * std::tanh((double(nbonds()) - p.No) / p.dN);
        if (nuc == GDP) Ub -= p.dUh;
        if (minus_end)  Ub -= p.Ua;
        return std::exp(-Ub);
    }

    // Moves the filament back to the centre of pol if an end has reached the
    // edge. Bookkeeping only: nothing physical depends on where in pol it is.
    void recentre_if_needed();
};
