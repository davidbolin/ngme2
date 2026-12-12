#ifndef NGME_H
#define NGME_H

#include <iostream>
#include <algorithm>
#include <numeric>
#include <string>
#include <vector>

#include "block.h"
#include "include/MatrixAlgebra.h"
#include "model.h"
// #include <chrono>

using std::vector;

enum Strategy { all, ws };

// Ngme = a list of repliacte models. Each replicate model is a BlockModel
// parameters(Ngme) = parameters(Ngme_replicate) (share the same parameter over
// replicate)
//    + parameters(Ngme_replicate_reff) (for each replicate)
// n_params = replicate.n_params + n_re_params * (n_repl - 1)
class Ngme : public Model {
private:
  // for each replicate
  vector<std::shared_ptr<BlockModel>> ngme_repls;
  int n_repl, n_params;

  vector<double> repl_probabilities;

  int sampling_strategy, num_threads_repl;

  std::mt19937 gen;
  std::discrete_distribution<int> weighted_sampler;

  bool debug;
  VectorXd stepsize;

  // for time profiling
  // std::chrono::milliseconds ngme_precond_time, ngme_grad_time, ngme_set_time,
  // ngme_get_time;
public:
  Ngme(const Rcpp::List &list_ngmes, unsigned long seed, int sampling_strategy,
       int num_threads_repl = 4, double start_sd = 0);

  // Unified compute entry
  void compute(bool with_precond = false, double eps = 1e-5) override;

  VectorXd get_parameter() override;
  void set_parameter_and_update(const VectorXd &p, bool with_precond) override;

  VectorXd get_stepsizes() override { return stepsize; }

  MatrixXd precond() override;
  VectorXd grad() override;

  // The layout is shared. Use the current chain state even if the first
  // replicate has not been sampled since the last parameter update.
  void add_log_jacobian_gradient(VectorXd &g, double scale) const {
    ngme_repls.front()->add_log_jacobian_gradient(g, current_param_, scale);
  }

  std::vector<std::string> get_par_names() const {
    return ngme_repls[0]->get_par_names();
  }

  int get_n_params() const override { return n_params; }

  // Highest probe budget any replicate of this chain is asking for, or -1 if
  // none is. The replicates share one budget for the same reason the chains do
  // -- they contribute to one gradient, so the budget adequate for the noisiest
  // of them governs -- hence the maximum rather than a mean.
  int suggest_trace_N() const {
    int want = -1;
    for (int i = 0; i < n_repl; i++)
      want = std::max(want, ngme_repls[i]->get_suggested_trace_N());
    return want;
  }

  // Switch every replicate over to the cost-based budget rule and hand back
  // whether any of them could. Called once, where the polish begins.
  // Tell every replicate that the polish has begun. Unconditional, unlike the
  // trace rule below, which may decline.
  void enter_polish_phase() {
    for (unsigned i = 0; i < ngme_repls.size(); i++)
      ngme_repls[i]->enter_polish_phase();
  }
  bool begin_polish_trace_rule() {
    bool any = false;
    for (int i = 0; i < n_repl; i++)
      any = ngme_repls[i]->begin_polish_trace_rule() || any;
    return any;
  }
  // The budget the cost rule wants, taken over replicates; -1 if none.
  int suggest_trace_N_cost() {
    int want = -1;
    for (int i = 0; i < n_repl; i++)
      want = std::max(want, ngme_repls[i]->suggest_trace_N_cost());
    return want;
  }
  void apply_trace_N(int N) {
    for (int i = 0; i < n_repl; i++)
      ngme_repls[i]->apply_trace_N(N);
  }

  vector<Rcpp::List> output() const {
    sync_all_repls_if_needed(false);
    vector<Rcpp::List> output;
    for (int i = 0; i < n_repl; i++) {
      output.push_back(ngme_repls[i]->output());
    }
    return output;
  }

  vector<vector<VectorXd>> get_VW() const {
    sync_all_repls_if_needed(false);
    vector<vector<VectorXd>> output;
    for (int i = 0; i < n_repl; i++) {
      output.push_back(ngme_repls[i]->get_VW());
    }
    return output;
  }

  void set_prev_VW(const vector<vector<VectorXd>> &prev_VW) {
    for (int i = 0; i < n_repl; i++) {
      ngme_repls[i]->set_prev_VW(prev_VW[i]);
    }
  }

  void burn_in(int iterations);

  double log_likelihood() const {
    sync_all_repls_if_needed(false);
    double ll = 0;
    for (int i = 0; i < n_repl; i++) {
      ll += ngme_repls[i]->log_likelihood();
    }
    return ll;
  }

private:
  // Caches for aggregated results
  Eigen::VectorXd last_grad_;
  bool grad_valid_{false};

  Eigen::MatrixXd last_precond_;
  double last_precond_eps_{1e-5};
  bool precond_valid_{false};

  // Current parameter vector and lazy-sync state for ws strategy.
  mutable Eigen::VectorXd current_param_;
  mutable std::vector<unsigned char> repl_dirty_;
  mutable std::vector<unsigned char> repl_precond_ready_;

  void sync_repl_if_needed(int idx, bool with_precond) const;
  void sync_all_repls_if_needed(bool with_precond) const;
};

#endif
