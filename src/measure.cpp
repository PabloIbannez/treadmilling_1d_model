#include "measure.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>

namespace {

std::FILE* open_or_die(const std::string& path, const char* mode) {
    std::FILE* fp = std::fopen(path.c_str(), mode);
    if (!fp) {
        std::fprintf(stderr, "cannot open %s\n", path.c_str());
        std::exit(1);
    }
    return fp;
}

double centre(const System& s) {
    return 0.5 * double(s.x_minus + s.x_plus) + double(s.offset);
}

}  // namespace

Measurements::Measurements(const System& sys, double wall_start)
    : p_(sys.p), dir_(sys.p.out),
      equil_step_(static_cast<int64_t>(sys.p.equil * double(sys.p.steps))),
      wall_start_(wall_start) {

    std::filesystem::create_directories(dir_);
    write_info(sys);

    traj_ = open_or_die(dir_ + "/traj.csv", "w");
    std::fprintf(traj_, "step,x_minus,x_plus,nbonds,"
                        "poly_minus,depoly_minus,poly_plus,depoly_plus\n");

    if (p_.snap_every > 0) {
        snap_ = open_or_die(dir_ + "/snapshots.bin", "wb");
        frame_.resize(static_cast<size_t>(p_.Lp));
    }

    gtp_plus_.assign(kProfile, 0);
    gtp_minus_.assign(kProfile, 0);
    bonds_plus_.assign(kProfile, 0);
    bonds_minus_.assign(kProfile, 0);
}

Measurements::~Measurements() {
    if (traj_) std::fclose(traj_);
    if (snap_) std::fclose(snap_);
}

// -----------------------------------------------------------------------------
//  info.txt — everything needed to interpret the other files
// -----------------------------------------------------------------------------
void Measurements::write_info(const System& sys) {
    std::FILE* fp = open_or_die(dir_ + "/info.txt", "w");

    std::fprintf(fp, "# 1D lattice model of FtsZ treadmilling, reservoir baths\n");
    std::fprintf(fp, "# lines are 'name = value'; '#' starts a comment\n\n");

    std::fprintf(fp, "# --- parameters\n");
    write_params(fp, p_);

    std::fprintf(fp, "\n# --- derived\n");
    std::fprintf(fp, "rho_minus = %.10g\n", sys.rho_minus);
    std::fprintf(fp, "nu_h = %.10g\n", sys.nu_h);
    std::fprintf(fp, "nu_r = %.10g\n", sys.nu_r);
    std::fprintf(fp, "mu = %.10g\n", p_.Ub0 + std::log(p_.rho_plus));
    // Equilibrium length from rho_plus = exp(-W), W = Ub0 - dU tanh(...)
    const double arg = (p_.Ub0 + std::log(p_.rho_plus)) / p_.dU;
    if (std::fabs(arg) < 1.0)
        std::fprintf(fp, "nbonds_equilibrium_estimate = %.4f\n",
                     p_.No + p_.dN * std::atanh(arg));

    std::fprintf(fp, "\n# --- files\n");
    std::fprintf(fp,
        "# traj.csv: one row every 'sample' steps. x_minus, x_plus are lab\n"
        "#   positions of the terminal monomers; nbonds = x_plus - x_minus;\n"
        "#   the event counters are cumulative since step 0.\n"
        "# snapshots.bin: frames of int64 step, offset, then\n"
        "#   uint8[Lp] pol cells: 0 empty, 1 monomer, 2 monomer whose bond\n"
        "#   towards (+) is GDP. Lab position of pol cell i = i + offset.\n"
        "# summary.txt: averages over steps >= equil*steps.\n"
        "# gtp_profile.csv: GTP fraction of the k-th bond from each end\n"
        "#   (k = 0 is the terminal bond).\n");
    std::fclose(fp);
}

// -----------------------------------------------------------------------------
//  Per sample
// -----------------------------------------------------------------------------
void Measurements::sample(int64_t step, const System& s) {
    std::fprintf(traj_, "%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld\n",
                 (long long)step,
                 (long long)(s.x_minus + s.offset), (long long)(s.x_plus + s.offset),
                 (long long)s.nbonds(),
                 (long long)s.n_poly_minus, (long long)s.n_depoly_minus,
                 (long long)s.n_poly_plus, (long long)s.n_depoly_plus);

    if (step < equil_step_) return;

    const double x = centre(s);
    if (n_acc_ == 0) {
        t0_ = step;
        x0_ = x;
        c0_poly_minus_ = s.n_poly_minus;  c0_depoly_minus_ = s.n_depoly_minus;
        c0_poly_plus_  = s.n_poly_plus;   c0_depoly_plus_  = s.n_depoly_plus;
    }
    const double t = double(step - t0_), dx = x - x0_;
    s_t_ += t;  s_x_ += dx;  s_tt_ += t * t;  s_tx_ += t * dx;

    const double len = double(s.nbonds());
    s_len_ += len;  s_len2_ += len * len;

    // GTP profile. Bond x_minus is the (-) terminal one, x_plus - 1 the (+) one.
    const int64_t m = std::min<int64_t>(s.nbonds(), kProfile);
    for (int64_t k = 0; k < m; ++k) {
        if (s.bond[s.x_plus - 1 - k] == GTP) ++gtp_plus_[k];
        if (s.bond[s.x_minus + k] == GTP)    ++gtp_minus_[k];
        ++bonds_plus_[k];
        ++bonds_minus_[k];
    }

    const int64_t prod = std::max<int64_t>(1, p_.steps - equil_step_);
    const int b = static_cast<int>(std::min<int64_t>(kBlocks - 1,
                                   (step - equil_step_) * kBlocks / prod));
    if (!block_seen_[b]) { block_seen_[b] = true; block_t0_[b] = step; block_x0_[b] = x; }
    block_t1_[b] = step;
    block_x1_[b] = x;

    ++n_acc_;
    last_acc_step_ = step;
}

// -----------------------------------------------------------------------------
//  Snapshot: the pol array
// -----------------------------------------------------------------------------
void Measurements::snapshot(int64_t step, const System& s) {
    if (!snap_ || n_snaps_ >= p_.snap_max) return;

    std::fill(frame_.begin(), frame_.end(), 0);
    for (int64_t i = s.x_minus; i <= s.x_plus; ++i)
        frame_[i] = (i < s.x_plus && s.bond[i] == GDP) ? 2 : 1;

    const int64_t head[2] = {step, s.offset};
    std::fwrite(head, sizeof(int64_t), 2, snap_);
    std::fwrite(frame_.data(), 1, frame_.size(), snap_);
    ++n_snaps_;
}

// -----------------------------------------------------------------------------
//  summary.txt and the GTP profile
// -----------------------------------------------------------------------------
void Measurements::report(int64_t steps_done, const System& s, double wall_now,
                          bool finished) {
    std::fflush(traj_);
    if (snap_) std::fflush(snap_);

    std::FILE* fp = open_or_die(dir_ + "/summary.txt", "w");
    std::fprintf(fp, "finished = %d\n", finished ? 1 : 0);
    std::fprintf(fp, "steps_done = %lld\n", (long long)steps_done);
    std::fprintf(fp, "wall_seconds = %.1f\n", wall_now - wall_start_);
    std::fprintf(fp, "samples_used = %lld\n", (long long)n_acc_);
    std::fprintf(fp, "n_recentre = %lld\n", (long long)s.n_recentre);
    std::fprintf(fp, "snapshots = %lld\n", (long long)n_snaps_);

    if (n_acc_ > 1) {
        const double n = double(n_acc_);
        const double span = double(last_acc_step_ - t0_);
        const double mean_len = s_len_ / n;
        // Least-squares slope of the centre against time.
        const double slope = (n * s_tx_ - s_t_ * s_x_) / (n * s_tt_ - s_t_ * s_t_);
        const double per = 1e6 / span;   // counts over the span -> per 1e6 steps

        std::fprintf(fp, "\n# averages over the production part; rates per 1e6 steps\n");
        std::fprintf(fp, "mean_nbonds = %.4f\n", mean_len);
        std::fprintf(fp, "std_nbonds = %.4f\n", std::sqrt(std::max(0.0, s_len2_ / n - mean_len * mean_len)));
        std::fprintf(fp, "velocity = %.6f\n", slope * 1e6);
        // Error bar from the spread of the block velocities (complete blocks only).
        double sv = 0, sv2 = 0;
        int nb = 0;
        for (int b = 0; b < kBlocks; ++b) {
            if (!block_seen_[b] || block_t1_[b] <= block_t0_[b]) continue;
            if (b + 1 < kBlocks && !block_seen_[b + 1]) continue;   // still filling
            const double v = 1e6 * (block_x1_[b] - block_x0_[b]) / double(block_t1_[b] - block_t0_[b]);
            sv += v;  sv2 += v * v;  ++nb;
        }
        if (nb > 1) {
            const double m = sv / nb;
            std::fprintf(fp, "velocity_err = %.6f\n",
                         std::sqrt(std::max(0.0, sv2 / nb - m * m) / double(nb - 1)));
            std::fprintf(fp, "velocity_blocks = %d\n", nb);
        }
        std::fprintf(fp, "displacement = %.2f\n", centre(s) - x0_);
        std::fprintf(fp, "rate_poly_minus = %.4f\n", per * double(s.n_poly_minus - c0_poly_minus_));
        std::fprintf(fp, "rate_depoly_minus = %.4f\n", per * double(s.n_depoly_minus - c0_depoly_minus_));
        std::fprintf(fp, "rate_poly_plus = %.4f\n", per * double(s.n_poly_plus - c0_poly_plus_));
        std::fprintf(fp, "rate_depoly_plus = %.4f\n", per * double(s.n_depoly_plus - c0_depoly_plus_));
    }
    std::fclose(fp);

    fp = open_or_die(dir_ + "/gtp_profile.csv", "w");
    std::fprintf(fp, "k,gtp_from_plus,gtp_from_minus\n");
    for (int k = 0; k < kProfile; ++k) {
        const double a = bonds_plus_[k]  ? double(gtp_plus_[k])  / double(bonds_plus_[k])  : NAN;
        const double b = bonds_minus_[k] ? double(gtp_minus_[k]) / double(bonds_minus_[k]) : NAN;
        std::fprintf(fp, "%d,%.6f,%.6f\n", k, a, b);
    }
    std::fclose(fp);
}
