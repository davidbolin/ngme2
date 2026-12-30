#include "../operator.h"

FieldScale::FieldScale(const Rcpp::List &op)
    : Operator(op), child(OperatorFactory::create(op["operator"])),
      F(Rcpp::as<MatrixXd>(op["F"])), scale_Z(Rcpp::as<bool>(op["scale_Z"])),
      p(child->get_n_theta_K()) {
  if (F.rows() != h.size() || F.rows() != child->getK().rows() ||
      F.cols() + p != n_theta_K)
    throw std::invalid_argument("field_scale: incompatible operator and design");
}

// Z K^-1 maps innovations to field values. Scale on the left of Z when
// nontrivial, or equivalently on the right of K by the inverse when Z = I.
VectorXd FieldScale::multiplier(const VectorXd &theta) const {
  if (theta.size() != n_theta_K)
    throw std::invalid_argument("field_scale: incorrect parameter length");
  VectorXd x = F * theta.tail(F.cols());
  VectorXd mult = ((scale_Z ? 1.0 : -1.0) * x.array()).exp();
  if (!mult.allFinite() || !mult.cwiseInverse().allFinite())
    throw std::runtime_error("field_scale: scale or inverse is non-finite");
  return mult;
}

void FieldScale::build_KZ(const VectorXd &theta) {
  const VectorXd mult = multiplier(theta);
  child->build_KZ(theta.head(p));
  if (scale_Z) {
    K = child->getK();
    Z = mult.asDiagonal() * child->getZ();
  } else {
    K = child->getK() * mult.asDiagonal();
    Z = child->getZ();
  }
}

bool FieldScale::update_dKdZ(const VectorXd &theta) {
  if (!cur_opts_)
    return false;
  UpdateOptions opts = *cur_opts_;
  opts.compute_d2K = opts.compute_d2K || opts.compute_HK_trace;
  if (!opts.fix_mask_thetaK.empty())
    opts.fix_mask_thetaK.resize(p);
  child->update_all(theta.head(p), opts);

  const VectorXd mult = multiplier(theta);
  for (int j = 0; j < p; ++j) {
    if (scale_Z) {
      dK[j] = child->get_dK(j);
      dZ[j] = mult.asDiagonal() * child->get_dZ(j);
    } else {
      dK[j] = child->get_dK(j) * mult.asDiagonal();
      dZ[j].setZero();
    }
  }
  const bool has_mask =
      static_cast<int>(cur_opts_->fix_mask_thetaK.size()) == n_theta_K;
  for (int j = 0; j < F.cols(); ++j) {
    if (has_mask && cur_opts_->fix_mask_thetaK[p + j]) {
      dK[p + j].setZero();
      dZ[p + j].setZero();
      continue;
    }
    if (scale_Z) {
      dK[p + j].setZero();
      dZ[p + j] = F.col(j).asDiagonal() * Z;
    } else {
      dK[p + j] = K * (-F.col(j)).asDiagonal();
      dZ[p + j].setZero();
    }
  }
  return true;
}

// log |K| = log |K_child| - sum(F gamma) for column scaling. Only
// gamma has zero trace under centering. Keep the child's range scores.
bool FieldScale::compute_traces_structured(const VectorXd &,
                                            const UpdateOptions &opts) {
  if (!opts.prefer_analytic_dK || !opts.compute_dK)
    return false;
  if (opts.compute_trace) {
    if (p && !child->traces_ready())
      return false;
    trace_vals = VectorXd::Zero(n_theta_K);
    trace_vals.head(p) = child->get_trace_trK();
    if (!scale_Z)
      trace_vals.tail(F.cols()) = -F.colwise().sum().transpose();
  }
  if (opts.compute_HK_trace) {
    if (child->get_HK_trace().rows() != p)
      return false;
    HK_trace = MatrixXd::Zero(n_theta_K, n_theta_K);
    HK_trace.topLeftCorner(p, p) = child->get_HK_trace();
  }
  return true;
}
