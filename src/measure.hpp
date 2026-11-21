#pragma once
// -----------------------------------------------------------------------------
//  Everything that is measured, and every file that is written.
//
//  Written during the run (so a run can be inspected while it goes):
//    info.txt           parameters, derived constants, file formats. At start.
//    traj.csv           one row per sample, streamed.
//    snapshots.bin      the pol array, if --snap_every > 0, streamed.
//  Rewritten at every progress report, and at the end:
//    summary.txt        averages over the production part of the run.
//    gtp_profile.csv    GTP fraction vs distance from each end.
// -----------------------------------------------------------------------------
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "system.hpp"

class Measurements {
public:
    Measurements(const System& sys, double wall_start);
    ~Measurements();

    // Trajectory row, and the averages once past the transient.
    void sample(int64_t step, const System& sys);

    // One frame of snapshots.bin.
    void snapshot(int64_t step, const System& sys);

    // Rewrites summary.txt and the GTP profile with what is accumulated so far.
    void report(int64_t steps_done, const System& sys, double wall_now, bool finished);

    static constexpr int kProfile = 25;   // bonds tracked from each end

private:
    void write_info(const System& sys);

    const Params p_;
    const std::string dir_;
    const int64_t equil_step_;
    const double wall_start_;

    std::FILE* traj_ = nullptr;
    std::FILE* snap_ = nullptr;
    int64_t n_snaps_ = 0;
    std::vector<uint8_t> frame_;   // pol cells

    // --- accumulated over the production part --------------------------------
    int64_t n_acc_ = 0;
    int64_t t0_ = 0;
    double  x0_ = 0;
    double  s_t_ = 0, s_x_ = 0, s_tt_ = 0, s_tx_ = 0;   // for the drift fit
    double  s_len_ = 0, s_len2_ = 0;
    std::vector<int64_t> gtp_plus_, gtp_minus_, bonds_plus_, bonds_minus_;

    // Event counters at the start of the production part.
    int64_t c0_poly_minus_ = 0, c0_depoly_minus_ = 0;
    int64_t c0_poly_plus_ = 0, c0_depoly_plus_ = 0;
    int64_t last_acc_step_ = 0;

    // Velocity per block, for its error bar: the production part is cut into
    // kBlocks pieces and the centre recorded at the first and last sample of each.
    static constexpr int kBlocks = 8;
    int64_t block_t0_[kBlocks] = {}, block_t1_[kBlocks] = {};
    double  block_x0_[kBlocks] = {}, block_x1_[kBlocks] = {};
    bool    block_seen_[kBlocks] = {};
};
