#include <cmath>
#include <stdexcept>
#include <tuple>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Rcpp.h>
#include <RcppEigen.h>
#include <tvdenoising.h>
#include "utils.h"
#include "linearsystem.h"
#include "kf_utils.h"

// [[Rcpp::depends(RcppEigen)]]

typedef Eigen::COLAMDOrdering<int> Ord;

using Rcpp::NumericVector;
using Rcpp::IntegerVector;
using Eigen::SparseMatrix;
using Eigen::SparseQR;
using Eigen::ArrayXd;
using Eigen::VectorXd;
using Eigen::MatrixXd;
using Eigen::Map;

LinearSystem linear_system;

double tf_gauss_loss(const VectorXd& y,
                     const VectorXd& theta,
                     const ArrayXd& weights) {
  return 0.5 * ((y - theta).array() * weights.sqrt()).matrix().squaredNorm();
}

double tf_penalty(const VectorXd& theta, const NumericVector& xd, double lam, int k) {
  Eigen::VectorXd Dv = Dkv(theta, k + 1, xd, true);
  return lam * Dv.lpNorm<1>();
}


// Gaussian only
double tf_objective(const VectorXd& y, const VectorXd& theta,
                    const NumericVector& xd,
                    const ArrayXd& weights, double lam, int k) {
  return tf_gauss_loss(y, theta, weights) + tf_penalty(theta, xd, lam, k);
}

// Matches initialization from package glmgen
// Not used in these ADMM updates (projection via Legendre polynomials is
// more stable, but left here as a reference implementation).
std::tuple<VectorXd,int> init_theta_nullspace(const VectorXd& y, const
    SparseMatrix<double>& penalty_mat) {
  SparseQR<SparseMatrix<double>, Ord> qr;
  qr.compute(penalty_mat.transpose());
  // Project y onto rowspace of C^{k+1}
  VectorXd beta = qr.solve(y);
  // Subtract residual off rowspace-projection to obtain nullspace projection.
  return std::make_tuple(y - (penalty_mat.transpose()) * beta, int(qr.info()));
}

VectorXd init_u(const VectorXd& residual, const NumericVector& xd, int k,
    const ArrayXd& weights) {
  // (Dk)^T u = y - \theta, from stationarity
  SparseQR<SparseMatrix<double>, Ord> qr;
  SparseMatrix<double> dk_mat = get_dk_mat(k, xd, false);
  qr.compute(dk_mat.transpose());
  return qr.solve((residual.array()*weights).matrix());
}

void admm_single_lambda(int n, const Eigen::VectorXd& y, 
  const Eigen::VectorXd& x_lat, const Eigen::VectorXd& x_long, double space_tolerance_ratio,
  int n_cols, int n_rows, const Eigen::VectorXd& weights, int k, int& iter, int byrow,
  Eigen::VectorXd& theta, double lam, double rho, 
  int max_iter, double tol) {
  // Initialize internals; same k for all paths
  //VectorXd wy = (y*weights).matrix();
  double rr1 = 0, rr2 = 0, ss1 = 0, ss2 = 0, ss3 = 0;
  
  MatrixXd Dth1_tmp = MatrixXd::Zero(n_rows - k, n_cols);
  MatrixXd z1_mat = MatrixXd::Zero(n_rows - k, n_cols); // each col: for each col in data
  MatrixXd u1_mat = MatrixXd::Zero(n_rows - k, n_cols); // for equality constraint: z1=D*theta
  MatrixXd z1_mat_old(z1_mat);
  //MatrixXd u1_mat_old(u1_mat);
  
  VectorXd theta2 = VectorXd::Zero(n);
  MatrixXd theta2_mat = MatrixXd::Zero(n_cols, n_rows); // for each row in data
  VectorXd u3 = VectorXd::Zero(n); //theta=theta2
  //VectorXd theta2_old(theta2);
  MatrixXd theta2_mat_old(theta2_mat);
  //VectorXd u3_old(u3);

  MatrixXd Dth2_tmp = MatrixXd::Zero(n_cols - k, n_rows);
  MatrixXd z2_mat = MatrixXd::Zero(n_cols - k, n_rows); // each col: for each row in data
  MatrixXd u2_mat = MatrixXd::Zero(n_cols - k, n_rows); // z2=D*theta2
  MatrixXd z2_mat_old(z2_mat);
  //MatrixXd u2_mat_old(u2_mat);

  // Perform ADMM updates 
  iter = 0;
  for (iter = 1; iter < max_iter; iter++) {
    if (iter % 1000 == 0) Rcpp::checkUserInterrupt(); // check if killed

    /*************** Primal Updates ***************/
    // primal `theta` update for each column
    VectorXd adj_mean(n_rows);
    for (int i = 0; i < n_cols; i++) {
      // Construct the index vector to extract components from the parameter vectors
      adj_mean = z1_mat.col(i) + u1_mat.col(i);
      VectorXd yw = (y + 2 * rho * (theta2 - u3)) / (2 * rho + 1);
      double rho_w = 2 * rho / (2 * rho + 1);
      // Construct and compute the linear system
      LinearSystem linear_system;
      linear_system.construct(yw, n_rows, true, i, false, weights, x_lat, x_long, k, 
        rho_w, space_tolerance_ratio);
      // Compute the linear system solution
      VectorXd sol(n_rows);
      sol = linear_system.solve(adj_mean);
      // Update the primal parameters
      for (int j = 0; j < n_rows; j++) {
        int idc = i * n_rows + j;
        theta(idc) = sol(j);
      }
    }

    /*************** Auxiliary Updates ***************/
    // auxiliary `theta2` update for each row
    adj_mean.resize(n_cols);
    for (int j = 0; j < n_rows; j++) {
      // Construct the linear system
      VectorXd yw = theta + u3;
      double rho_w = 0.5; // 1/2
      adj_mean = z2_mat.col(j) + u2_mat.col(j);
      LinearSystem linear_system;
      linear_system.construct(yw, n_rows, true, j, true, weights, x_lat, x_long, k, 
        rho_w, space_tolerance_ratio);  
      // Compute the linear system solution
      VectorXd sol2 = linear_system.solve(adj_mean);
      // Update the auxiliary variable parameters
      theta2_mat.col(j) = sol2;
      for (int i = 0; i < n_cols; i++) {
        int idc = i + j * n_cols; 
        theta2(idc) = sol2(i);
      }
    }

    // auxiliary `z1` and dual `u1` updates for each col
    int idc;
    VectorXd theta_seg(n_rows);
    VectorXd x_seg(n_rows);
    VectorXd tmp(n_rows - k);
    for (int i = 0; i < n_cols; i++) {
      for (int j = 0; j < n_rows; j++) { // col i
        idc = i + j * n_cols;
        theta_seg(j) = theta(idc);
        x_seg(j) = x_lat(idc);
      }
      Dth1_tmp.col(i) = Dkv(theta_seg, k, Rcpp::wrap(x_seg));
      tmp = Dth1_tmp.col(i) - u1_mat.col(i);
      z1_mat.col(i) = tf_dp(tmp, lam / rho);
      // dual update
      u1_mat.col(i) += z1_mat.col(i) - Dth1_tmp.col(i);
    }

    // auxiliary `z2` and dual `z2` updates for each row
    VectorXd x_seg2(n_cols);
    VectorXd tmp2(n_cols - k);
    for (int j = 0; j < n_rows; j++) {
      for (int i = 0; i < n_cols; i++) { // row j
        idc = j * n_cols + i;
        x_seg2(i) = x_long(idc);
      }
      Dth2_tmp.col(j) = Dkv(theta2_mat.col(j), k, Rcpp::wrap(x_seg2));
      tmp2 = Dth2_tmp.col(j) - u2_mat.col(j);
      z2_mat.col(j) = tf_dp(tmp2, lam / rho);
      // dual update
      u2_mat.col(j) += z2_mat.col(j) - Dth2_tmp.col(j);
    }

    // Dual Update
    u3 += theta - theta2;

    // Check for convergence
    int n_scale = n_cols * (n_rows - k);
    rr1 = 0, rr2 = 0, ss1 = 0, ss2 = 0, ss3 = 0; // reinitialize the res
    for (int i = 0; i < n_cols; i++) {
      for (int j = 0; j < n_rows; j++) {
        idc = i + j * n_cols;
        x_seg(j) = x_lat(idc);
      }
      rr1 += (Dth1_tmp.col(i) - z1_mat.col(i)).norm() / n_scale;
      ss1 += rho * Dktv(z1_mat.col(i) - z1_mat_old.col(i), k, Rcpp::wrap(x_seg)).norm() / n_scale;
      ss2 += rho * Dktv(theta2_mat.col(i) - theta2_mat_old.col(i), k, Rcpp::wrap(x_seg)).norm() / (n_cols * n_rows);
    }
    n_scale = n_rows * (n_cols - k);
    for (int j = 0; j < n_rows; j++) {
      for (int i = 0; i < n_cols; i++) {
        idc = i + j * n_cols;
        x_seg2(i) = x_long(idc);
      }
      rr2 += (Dth2_tmp.col(j) - z2_mat.col(j)).norm() / n_scale;
      ss3 += rho * Dktv(z2_mat.col(j) - z2_mat_old.col(j), k, Rcpp::wrap(x_seg)).norm() / n_scale;
    }
    Rcpp::Rcout << "iter " << iter << ": primal residuals: " << rr1+rr2 << "; dual residuals: " << ss1+ss2+ss3 << "\n";
    Rcpp::Rcout << "dual residuals" << ss1 << "," << ss2 << "," << ss3 << std::endl;
    if (rr1 + rr2 < tol && ss1 + ss2 + ss3 < tol) 
      break;
    
    // Update:
    z1_mat_old = z1_mat;
    z2_mat_old = z2_mat;
    theta2_mat_old = theta2_mat;
  }
}

// [[Rcpp::export]]
Rcpp::List admm_lambda_out(
  Eigen::VectorXd const y,
  Eigen::VectorXd x_lat,
  Eigen::VectorXd x_long,
  int n_cols, int n_rows,
  Eigen::VectorXd const weights,
  int k,
  double lambda,
  int max_iter, 
  double rho_scale,
  double tol,
  double space_tolerance_ratio,
  bool by_row) {

  int n = y.size();
  Eigen::VectorXd theta(n);
  int iter = 0;
  admm_single_lambda(n, y, x_lat, x_long, space_tolerance_ratio,
      n_cols, n_rows, weights, k, iter, by_row,
      theta, lambda, lambda * rho_scale, max_iter, tol);
    
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("theta") = theta,
    Rcpp::Named("iters") = iter
  );
  return out;
}


//Rcpp::List admm_lambda_seq(
//  NumericVector x,
//  Eigen::VectorXd const y,
//  Eigen::ArrayXd const weights,
//  int k,
//  Eigen::VectorXd lambda,
//  int nlambda = 50,
//  double lambda_max = -1.0,
//  double lambda_min = -1.0,
//  double lambda_min_ratio = 1e-5,
//  int max_iter = 200,
//  double rho_scale = 1.0,
//  double tol = 1e-5,
//  int linear_solver = 2,
//  double space_tolerance_ratio = -1.0,
//  Rcpp::IntegerVector dim = Rcpp::IntegerVector::create(),
//  bool by_row = false) {
//
//  int n = x.size();
//  // If dim indicates matrix shape and we are given row-major input (by_row=true), reorder to column-major
//  bool reshape = (dim.size() == 2) && (dim[0] * dim[1] == n) && by_row;
//  NumericVector x_use = x;
//  Eigen::VectorXd y_use = y;
//  Eigen::ArrayXd w_use = weights;
//  if (reshape) {
//    int nrow = dim[0];
//    int ncol = dim[1];
//    Eigen::ArrayXd x_new(n);
//    Eigen::ArrayXd y_new(n);
//    Eigen::ArrayXd w_new(n);
//    for (int r = 0; r < nrow; ++r) {
//      for (int c = 0; c < ncol; ++c) {
//        int idx_row_major = r * ncol + c;
//        int idx_col_major = c * nrow + r;
//        x_new[idx_col_major] = x_use[idx_row_major];
//        y_new[idx_col_major] = y_use[idx_row_major];
//        w_new[idx_col_major] = w_use[idx_row_major];
//      }
//    }
//    x_use = x_new;
//    y_use = y_new;
//    w_use = w_new;
//  }
//
//  if (lambda[0] < tol / 100 && lambda_max <= 0) {
//    lambda_max = get_lambda_max(x_use, y_use, w_use, k);
//  }
//  get_lambda_seq(lambda, lambda_max, lambda_min, lambda_min_ratio, nlambda);
//
//
//  Eigen::MatrixXd theta(n, nlambda);
//  Rcpp::NumericVector objective_val(nlambda);
//  Rcpp::IntegerVector iters(nlambda);
//  Rcpp::IntegerVector dof(nlambda);
//
//  Eigen::MatrixXd alpha1(n-k, nlambda);
//  Eigen::MatrixXd alpha2(n-k, nlambda);
//  Eigen::MatrixXd theta2(n, nlambda);
//
//  // Initialize ADMM variables
//  // Project onto Legendre polynomials to initialize for largest lambda.
//  theta.col(0) = project_polynomials(x_use, y_use, w_use, k);
//  alpha.col(0) = Dkv(theta.col(0), k, x_use);
//  VectorXd u = init_u((theta.col(0) - y_use)/(lambda[0]*rho_scale), x_use, k, w_use);
//
//  for (int i = 0; i < nlambda; i++) {
//    Rcpp::checkUserInterrupt();
//    admm_single_lambda(n, y_use.array(), x_use, w_use, k,
//      theta.col(i), alpha.col(i), u,
//      iters[i], objective_val[i],
//      dk_mat_sq, denseD, s_seq, lambda[i], max_iter, lambda[i]*rho_scale,
//      tol, linear_solver, equal_space);
//    dof[i] = calc_degrees_of_freedom(alpha.col(i), k);
//    if (i + 1 < nlambda) {
//      theta.col(i + 1) = theta.col(i);
//      alpha.col(i + 1) = alpha.col(i);
//    }
//  }
//  Rcpp::List out = Rcpp::List::create(
//    Rcpp::Named("theta") = theta,
//    Rcpp::Named("alpha") = alpha,
//    Rcpp::Named("lambda") = lambda,
//    Rcpp::Named("tf_objective") = objective_val,
//    Rcpp::Named("iters") = iters,
//    Rcpp::Named("dof") = dof
//  );
//  return out;
//}
