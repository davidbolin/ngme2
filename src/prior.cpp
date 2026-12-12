#include "prior.h"
#define COMPLEX R_COMPLEX
#include <RcppEigen.h>
#undef COMPLEX
#include <cmath>
#include <stdexcept>

PriorSpec::PriorSpec(const Rcpp::List &spec)
    : type(Rcpp::as<string>(spec["type"])),
      params(Rcpp::as<VectorXd>(spec["param"])) {
  if (spec.containsElementNamed("target"))
    target = Rcpp::as<string>(spec["target"]);
  if (target != "coef" && target != "field")
    throw std::invalid_argument("prior target must be 'coef' or 'field'");
}

// Fixed effects and operator coefficients take either one shared specification
// or a list in parameter order. Neither supports field priors.
std::vector<PriorSpec> PriorSpec::coefficients(const Rcpp::List &specs, int n,
                                                const string &name) {
  if (n == 0 || specs.size() == 0)
    return std::vector<PriorSpec>(n);
  std::vector<PriorSpec> out;
  if (specs.containsElementNamed("type")) {
    out.assign(n, PriorSpec(specs));
  } else {
    if (specs.size() != n)
      throw std::invalid_argument("prior_" + name + " must have length " +
                                  std::to_string(n));
    out.reserve(n);
    for (int i = 0; i < n; ++i)
      out.emplace_back(Rcpp::as<Rcpp::List>(specs[i]));
  }
  for (const auto &prior : out)
    if (prior.target != "coef")
      throw std::invalid_argument(
          name + " prior target='field' is not supported; use target='coef'");
  return out;
}

// Shared coefficients contribute once across replicates. Field priors act
// on each node's linear predictor, including the fixed columns of the basis.
void PriorSpec::add_noise_score(
    Eigen::Ref<VectorXd> grad, const VectorXd &theta, const Eigen::MatrixXd &basis,
    double coefficient_weight, const std::vector<bool> &fixed) const {
  if (grad.size() == 0 || type == "none")
    return;

  const bool field = target == "field";
  VectorXd field_score;
  if (field) {
    VectorXd values = basis * theta;
    for (int i = 0; i < values.size(); ++i)
      values(i) = d_log_dens(values(i));
    field_score = basis.transpose() * values;
  }

  // The optimizer packs only the free coefficients.
  const int n = fixed.empty() ? grad.size() : fixed.size();
  int j = 0;
  for (int i = 0; i < n; ++i) {
    if (!fixed.empty() && fixed[i])
      continue;
    grad(j++) += field ? field_score(i)
                       : coefficient_weight * d_log_dens(theta(i));
  }
}

// log(pi(value; params))
double PriorSpec::log_dens(double value) const {
  if (type == "none") {
    return 0.0;
  } else if (type == "normal") {
    double mu = params(0);
    double prec = params(1);
    double sigma = 1.0 / std::sqrt(prec);
    return R::dnorm(value, mu, sigma, true);
  } else if (type == "inv.exponential") {
    double lambda = params(0);
    double lower = params.size() > 1 ? params(1) : 0.0;
    // value is theta on unconstrained scale, nu = lower + exp(theta)
    double exp_value = std::exp(value);
    double nu = lower + exp_value;
    return std::log(lambda) - lambda / nu - 2.0 * std::log(nu) + value;
  } else {
    throw std::invalid_argument("Unknown prior type");
  }
}

// d log(pi(value; params)) / d value
double PriorSpec::d_log_dens(double value) const {
  if (type == "none") {
    return 0;
  } else if (type == "normal") {
    double mu = params(0);
    double prec = params(1);
    double sigma = 1.0 / std::sqrt(prec);
    return (mu-value) / (sigma*sigma);
  } else if (type == "pc.sd") {
    // value = log(sd)
    // log(1/sd^2) = log(prec)
    // pi(log.prec) = pi(log.sd) * |1/2|
    double lambda = params(0);
    double tmp = exp(-value/2);
    return 2 * 0.25 * exp(-value - tmp*lambda) * lambda * (lambda - tmp);
  } else if (type == "half.cauchy") {
    // sigma ~ half-cauchy(0, gamma)
    // compute log_sigma
    double gamma = params(0);
    return (-exp(2*value) + gamma*gamma) / 
      (exp(2*value) + gamma*gamma);
  } else if (type == "inv.exponential") {
    double lambda = params(0);
    double lower = params.size() > 1 ? params(1) : 0.0;
    // value is theta, nu = lower + exp(theta)
    double exp_value = std::exp(value);
    double nu = lower + exp_value;
    return lambda * exp_value / (nu * nu) - 2.0 * exp_value / nu + 1.0;
  } else {
    throw std::invalid_argument("Unknown prior type");
  }
}
