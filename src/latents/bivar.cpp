#include "../operator.h"
#include "MatrixAlgebra.h"
// #include <chrono>

// ------- bivariate model -------
Bivar::Bivar(const Rcpp::List &operator_list)
    : Operator(operator_list),
      first(OperatorFactory::create(
          Rcpp::as<Rcpp::List>(operator_list["first"]))),
      second(OperatorFactory::create(
          Rcpp::as<Rcpp::List>(operator_list["second"]))),
      n_theta_1(first->get_n_theta_K()), n_theta_2(second->get_n_theta_K()),
      n(h.size() / 2),
      share_param(Rcpp::as<bool>(operator_list["share_param"])),
      fix_theta(Rcpp::as<bool>(operator_list["fix_theta"])),
      use_c_param(Rcpp::as<bool>(operator_list["use_c_param"])),
      bv_theta(Rcpp::as<double>(operator_list["bv_theta"])),
      fixed_c1(operator_list.containsElementNamed("c1")
                   ? Rcpp::as<double>(operator_list["c1"]) : 1.0),
      fixed_c2(operator_list.containsElementNamed("c2")
                   ? Rcpp::as<double>(operator_list["c2"]) : 1.0) {
  const int prefix = (fix_theta ? 1 : 2) + (use_c_param ? 2 : 0);
  if (first->get_h().size() != n || second->get_h().size() != n ||
      n_theta_K != prefix + n_theta_1 + (share_param ? 0 : n_theta_2) ||
      (share_param && (n_theta_1 != n_theta_2 ||
                       first->get_fix_mask_K() != second->get_fix_mask_K())))
    throw std::invalid_argument("bv: incompatible child dimensions or parameter layout");
}

std::vector<bool> Bivar::get_fix_mask_K() const {
  auto mask = first->get_fix_mask_K();
  if (!share_param) {
    const auto other = second->get_fix_mask_K();
    mask.insert(mask.end(), other.begin(), other.end());
  }
  mask.insert(mask.begin(), n_theta_K - mask.size(), false);
  return mask;
}

void Bivar::build_KZ(const VectorXd &theta_K) {
  int idx = 0;
  const double theta = fix_theta ? bv_theta : std::atan(theta_K(idx++));
  const double rho = theta_K(idx++);
  const double c1 = use_c_param ? std::exp(theta_K(idx++)) : fixed_c1;
  const double c2 = use_c_param ? std::exp(theta_K(idx++)) : fixed_c2;

  // In shared mode a single perturbation in Operator::update_all changes
  // both children, including both contributions to the output derivative.
  first->build_KZ(theta_K.segment(idx, n_theta_1));
  if (!share_param)
    idx += n_theta_1;
  second->build_KZ(theta_K.segment(idx, n_theta_2));

  // Fill by column so changes in the children's sparsity leave no stale
  // coefficients. The rotation mixes innovations, not the field output Z.
  const Matrix2d D = getD(theta, rho);
  K.setZero();
  K.reserve(2 * (first->getK().nonZeros() + second->getK().nonZeros()));
  Z.setZero();
  Z.reserve(first->getZ().nonZeros() + second->getZ().nonZeros());
  auto append = [&](const Operator &op, int block, double scale) {
    for (int j = 0; j < n; ++j) {
      K.startVec(block * n + j);
      for (int row = 0; row < 2; ++row) {
        const double weight = scale * D(row, block);
        for (SparseMatrix<double>::InnerIterator it(op.getK(), j); it; ++it)
          K.insertBack(row * n + it.row(), block * n + j) = weight * it.value();
      }
      Z.startVec(block * n + j);
      for (SparseMatrix<double>::InnerIterator it(op.getZ(), j); it; ++it)
        Z.insertBack(block * n + it.row(), block * n + j) = it.value();
    }
  };
  append(*first, 0, c1);
  append(*second, 1, c2);
  K.finalize();
  Z.finalize();
}

Matrix2d Bivar::getD(double theta, double rho) const {
  Matrix2d D;
  D(0, 0) = cos(theta) + rho * sin(theta);
  D(0, 1) = -sin(theta) * pow(1 + pow(rho, 2), 0.5);
  D(1, 0) = sin(theta) - rho * cos(theta);
  D(1, 1) = cos(theta) * pow(1 + pow(rho, 2), 0.5);
  return D;
}

Matrix2d Bivar::get_dD_theta(double theta, double rho) const {
  Matrix2d Dtheta;
  Dtheta(0, 0) = -sin(theta) + rho * cos(theta);
  Dtheta(0, 1) = -cos(theta) * pow(1 + pow(rho, 2), 0.5);
  Dtheta(1, 0) = cos(theta) + rho * sin(theta);
  Dtheta(1, 1) = -sin(theta) * pow(1 + pow(rho, 2), 0.5);
  return Dtheta;
}

Matrix2d Bivar::get_dD_rho(double theta, double rho) const {
  Matrix2d Drho;
  Drho(0, 0) = sin(theta);
  Drho(0, 1) = -sin(theta) * rho * pow(1 + pow(rho, 2), -0.5);
  Drho(1, 0) = -cos(theta);
  Drho(1, 1) = cos(theta) * rho * pow(1 + pow(rho, 2), -0.5);
  return Drho;
}

Matrix2d Bivar::get_dD2_theta(double theta, double rho) const {
  Matrix2d Dtheta2;
  Dtheta2(0, 0) = -cos(theta) - rho * sin(theta);
  Dtheta2(0, 1) = sin(theta) * pow(1 + pow(rho, 2), 0.5);
  Dtheta2(1, 0) = -sin(theta) + rho * cos(theta);
  Dtheta2(1, 1) = -cos(theta) * pow(1 + pow(rho, 2), 0.5);
  return Dtheta2;
}

Matrix2d Bivar::get_dD2_rho(double theta, double rho) const {
  MatrixXd Drho2(2, 2);
  Drho2(0, 0) = 0;
  Drho2(0, 1) = -sin(theta) * pow(1 + pow(rho, 2), -0.5);
  Drho2(0, 1) += sin(theta) * pow(rho, 2) * pow(1 + pow(rho, 2), -1.5);
  Drho2(1, 0) = 0;
  Drho2(1, 1) = cos(theta) * pow(1 + pow(rho, 2), -0.5);
  Drho2(1, 1) -= cos(theta) * pow(rho, 2) * pow(1 + pow(rho, 2), -1.5);
  return Drho2;
}

// ------- bivariate model only for matern normal model
bv_matern::bv_matern(const Rcpp::List &operator_list)
    : Operator(operator_list),
      first(std::make_shared<Matern>(
          Rcpp::as<Rcpp::List>(operator_list["first"]))),
      second(std::make_shared<Matern>(
          Rcpp::as<Rcpp::List>(operator_list["second"]))),
      n_theta_1(first->get_n_theta_K()), n_theta_2(second->get_n_theta_K()),
      n(h.size() / 2),
      share_param(Rcpp::as<bool>(operator_list["share_param"])),
      fix_theta(Rcpp::as<bool>(operator_list["fix_theta"])),
      dim(Rcpp::as<int>(operator_list["dim"])), alpha1(first->get_alpha()),
      alpha2(second->get_alpha()), nu1(alpha1 - 0.5 * dim),
      nu2(alpha2 - 0.5 * dim),
      bv_theta(Rcpp::as<double>(operator_list["bv_theta"])) {}

void bv_matern::build_KZ(const VectorXd &theta_K) {
  double theta;
  if (!fix_theta) {
    theta = atan(theta_K(0));
  } else {
    theta = bv_theta;
  }
  double rho = theta_K(1 - fix_theta);
  double sd1 = exp(theta_K(2 - fix_theta));
  double sd2 = exp(theta_K(3 - fix_theta));
  VectorXd theta_K1 = theta_K.segment(4 - fix_theta, n_theta_1);
  VectorXd theta_K2 = theta_K.segment(4 - fix_theta + n_theta_1, n_theta_2);
  Matrix2d D = getD(theta, rho);
  first->build_KZ(theta_K1);
  second->build_KZ(theta_K2);

  double kappa1 = exp(theta_K1[0]);
  double kappa2 = exp(theta_K2[0]);
  // c1 = sqrt(gamma(nu1) / (gamma(alpha1))) / (kappa1^(nu1) * (4*pi)^(d/4) *
  // sd1)

  // compute c1, and c2
  double c1 = sqrt(tgamma(nu1) / tgamma(alpha1)) / pow(kappa1, nu1) /
              pow(4 * M_PI, 0.25 * dim) / sd1;
  double c2 = sqrt(tgamma(nu2) / tgamma(alpha2)) / pow(kappa2, nu2) /
              pow(4 * M_PI, 0.25 * dim) / sd2;

  SparseMatrix<double> K00 =
      c1 * VectorXd::Constant(n, D(0, 0)).asDiagonal() * first->getK();
  SparseMatrix<double> K01 =
      c2 * VectorXd::Constant(n, D(0, 1)).asDiagonal() * second->getK();
  SparseMatrix<double> K10 =
      c1 * VectorXd::Constant(n, D(1, 0)).asDiagonal() * first->getK();
  SparseMatrix<double> K11 =
      c2 * VectorXd::Constant(n, D(1, 1)).asDiagonal() * second->getK();

  setSparseBlock(&K, 0, 0, K00);
  setSparseBlock(&K, 0, n, K01);
  setSparseBlock(&K, n, 0, K10);
  setSparseBlock(&K, n, n, K11);
}

Matrix2d bv_matern::getD(double theta, double rho) const {
  Matrix2d D;
  D(0, 0) = cos(theta) + rho * sin(theta);
  D(0, 1) = -sin(theta) * pow(1 + pow(rho, 2), 0.5);
  D(1, 0) = sin(theta) - rho * cos(theta);
  D(1, 1) = cos(theta) * pow(1 + pow(rho, 2), 0.5);
  return D;
}

Matrix2d bv_matern::get_dD_theta(double theta, double rho) const {
  Matrix2d Dtheta;
  Dtheta(0, 0) = -sin(theta) + rho * cos(theta);
  Dtheta(0, 1) = -cos(theta) * pow(1 + pow(rho, 2), 0.5);
  Dtheta(1, 0) = cos(theta) + rho * sin(theta);
  Dtheta(1, 1) = -sin(theta) * pow(1 + pow(rho, 2), 0.5);
  return Dtheta;
}

Matrix2d bv_matern::get_dD_rho(double theta, double rho) const {
  Matrix2d Drho;
  Drho(0, 0) = sin(theta);
  Drho(0, 1) = -sin(theta) * rho * pow(1 + pow(rho, 2), -0.5);
  Drho(1, 0) = -cos(theta);
  Drho(1, 1) = cos(theta) * rho * pow(1 + pow(rho, 2), -0.5);
  return Drho;
}

Matrix2d bv_matern::get_dD2_theta(double theta, double rho) const {
  Matrix2d Dtheta2;
  Dtheta2(0, 0) = -cos(theta) - rho * sin(theta);
  Dtheta2(0, 1) = sin(theta) * pow(1 + pow(rho, 2), 0.5);
  Dtheta2(1, 0) = -sin(theta) + rho * cos(theta);
  Dtheta2(1, 1) = -cos(theta) * pow(1 + pow(rho, 2), 0.5);
  return Dtheta2;
}

Matrix2d bv_matern::get_dD2_rho(double theta, double rho) const {
  MatrixXd Drho2(2, 2);
  Drho2(0, 0) = 0;
  Drho2(0, 1) = -sin(theta) * pow(1 + pow(rho, 2), -0.5);
  Drho2(0, 1) += sin(theta) * pow(rho, 2) * pow(1 + pow(rho, 2), -1.5);
  Drho2(1, 0) = 0;
  Drho2(1, 1) = cos(theta) * pow(1 + pow(rho, 2), -0.5);
  Drho2(1, 1) -= cos(theta) * pow(rho, 2) * pow(1 + pow(rho, 2), -1.5);
  return Drho2;
}
