#pragma once
// -----------------------------------------------------------------------------
//  Model parameters. Defaults are the values used in the paper, except where
//  noted. Every field can be set from the command line as --name value.
// -----------------------------------------------------------------------------
#include <cstdint>
#include <cstdio>
#include <string>

struct Params {
    // --- the two knobs the paper explores -----------------------------------
    double Ua       = 3.0;    // anchoring free energy of a surface monomer, kT
    double nuh_star = 0.68;   // hydrolysis rate relative to the (+) end on-rate:
                              //   nu_h = nuh_star * rho_plus per bond and step
    double dr       = 0.0;    // faster nucleotide replacement on the (+) half of the filament:
                              //   nu_r(bond) = nu_r [1 + dr tanh(position - centre)].
                              //   Competes with Ua (SI section 3c); 0 = the main model.
    double nur_ratio = 3.0;   // nu_r / nu_h, nucleotide replacement over hydrolysis at the bonds;
                              //   the interior holds GTP a fraction nur_ratio / (1 + nur_ratio).

    // --- bond energies, in kT -----------------------------------------------
    double Ub0 = 6.0;   // GTP bond energy (the (+) end value)
    double dUh = 3.0;   // weakening when GTP -> GDP, Delta U_h of the paper
    double dU  = 1.0;   // amplitude of the length-dependent term
    double No  = 40.0;  // crossover length, in bonds
    double dN  = 10.0;  // crossover width

    // --- the two reservoirs --------------------------------------------------
    // Both baths are so large that their densities never change:
    //   bulk (solution), feeding the (+) end:     rho_plus
    //   surface (membrane), feeding the (-) end:  rho_minus = rho_plus * exp(Ua)
    // Only the filament is simulated. rho_plus and Ub0 enter the physics only as
    // mu = Ub0 + ln(rho_plus); on its own rho_plus just sets the time unit.
    // pol[0 .. Lp-1] holds the bonded monomers, contiguous, and is re-centred
    // when an end reaches the edge, so Lp only has to hold the filament.
    double  rho_plus = 0.005;
    int64_t Lp = 256;

    // --- run control ---------------------------------------------------------
    int64_t  steps      = 100000000;  // MC steps
    int64_t  sample     = 1000;       // measure every this many steps
    double   equil      = 0.2;        // fraction of the run discarded as transient
    int64_t  init_len   = 41;         // initial number of monomers
    uint64_t seed       = 20260930;
    uint64_t rep        = 0;          // replica index, selects the RNG stream
    int64_t  snap_every = 0;          // write a snapshot every
                                      // this many steps (0 = never)
    int64_t  snap_max   = 10000;      // stop writing snapshots after this many
    std::string out     = "out";      // output directory
};

// Parses --name value pairs into p. Exits with a message on bad input or --help.
void parse_args(int argc, char** argv, Params& p);

// Writes every parameter as "name = value", one per line.
void write_params(std::FILE* fp, const Params& p);
