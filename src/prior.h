#ifndef NGME_PRIOR_H
#define NGME_PRIOR_H

#include <Eigen/Dense>
#include <string>
#include <vector>

#define COMPLEX R_COMPLEX
#include <Rcpp.h>
#undef COMPLEX

using Eigen::VectorXd;
using std::string;

struct PriorSpec {
  string type{"none"};
  VectorXd params;
  string target{"coef"};

  PriorSpec() = default;
  explicit PriorSpec(const Rcpp::List &spec);
  static std::vector<PriorSpec> coefficients(const Rcpp::List &specs, int n,
                                              const string &name);

  double log_dens(double value) const;
  double d_log_dens(double value) const;
  void add_noise_score(Eigen::Ref<VectorXd> grad, const VectorXd &theta,
                       const Eigen::MatrixXd &basis, double coefficient_weight,
                       const std::vector<bool> &fixed = {}) const;
};

#endif
