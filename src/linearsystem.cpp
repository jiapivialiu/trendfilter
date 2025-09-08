#include <cmath>
#include <stdexcept>
#include <tuple>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Rcpp.h>
#include <RcppEigen.h>
#include "utils.h"
#include "kf_utils.h"
#include "linearsystem.h"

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

// only consider KF as the linear system solver
void LinearSystem::construct(const Eigen::VectorXd& y, int n_row, 
    bool by_row, int path_id, bool per_row,
    const Eigen::ArrayXd& weights, const Eigen::VectorXd& x_lat, 
    const Eigen::VectorXd& x_long, int k, double rho, 
    double space_tolerance_ratio) {
  // Construct the index vector for the segment
  int n_col = y.size() / n_row;
  int n = per_row ? n_col : n_row;

  // Initialize y_seg, w_seg, x_seg
  y_seg = VectorXd::Zero(n);
  w_seg = VectorXd::Zero(n);
  VectorXd x_seg = VectorXd::Zero(n);

  // Extract the segment of signals, weights, and locations according to idx
  for (int i = 0; i < n; i++) {
    int idc = per_row ? path_id * n_row + i : path_id + i * n_row;
    if (idc < 0 || idc >= n_col * n_row) {
      throw std::invalid_argument("Index out of bounds.");
    }
    y_seg(i) = y(idc);
    w_seg(i) = weights(idc);
    x_seg(i) = per_row ? x_long(idc) : x_lat(idc);
  }
  
  // Construct transition matrix-related---`denseD`, `s_seq`---for this segment
  // check if `x` is equally spaced
  equal_space = is_equal_space(x_seg, space_tolerance_ratio < 0 ? std::sqrt(
      Eigen::NumTraits<double>::epsilon()) : space_tolerance_ratio);
  // initialize with the size of nonzero values in `dk_mat`
  Dseq = MatrixXd::Zero(n - k, k + 1);
  s_seq = equal_space ? VectorXd::Zero(1) : VectorXd::Zero(n);
  configure_denseD(x_seg, Dseq, s_seq, k, equal_space);

  LinearSystem::kf_init(n, k, rho, Dseq, s_seq);
}

// test the `LinearSystem::construct` function


Eigen::VectorXd LinearSystem::solve(const Eigen::VectorXd& adj_mean) {
  Eigen::VectorXd sol;
  LinearSystem::kf_iter(adj_mean, sol);
  return sol;
}

void LinearSystem::kf_init(int n, int k, double rho, const Eigen::MatrixXd& Dseq, 
    const Eigen::VectorXd& s_seq) {
  // construct transition matrix A:
  T = MatrixXd::Zero(k, k);
  T.block(1, 0, k - 1, k - 1).diagonal() = VectorXd::Ones(k - 1);
  // other initialization: 
  a1 = VectorXd::Zero(k);
  at = MatrixXd::Zero(k, n + 1);
  P1 = MatrixXd::Zero(k, k);
  Pt = MatrixXd::Zero(k * k, n + 1);
  P1inf = MatrixXd::Identity(k, k);
  Pinf = MatrixXd::Zero(k * k, n + 1);
  Pinf.col(0) = Map<Eigen::VectorXd>(P1inf.data(), k * k);
  // forward: 
  d = 0;
  rankp = k;
  vt_b = 0.0;
  Ft_b = 0.0;
  Finf_b = 0.0;
  vt = VectorXd::Zero(n);
  Ft = VectorXd::Zero(n);
  Finf = VectorXd::Zero(n);
  Kt = MatrixXd::Zero(k, n);
  Kinf = MatrixXd::Zero(k, n);
  Kt_b = VectorXd::Zero(k);
  Kinf_b = VectorXd::Zero(k);
  RQR = s_seq.array().square().inverse();
  RQR *= 1 / rho; 
  T.row(0) = Dseq.row(0);
  // backward: 
  r = VectorXd::Zero(k);
  r1 = VectorXd::Zero(k);
  rtmp = VectorXd::Zero(k);
  L0 = MatrixXd::Zero(k, k);
  L1 = MatrixXd::Zero(k, k);
  Ptemp = MatrixXd::Zero(k, k);
}

void LinearSystem::kf_iter(const Eigen::VectorXd& c, Eigen::VectorXd& sol) {
  int n = y_seg.size();
  int k = a1.size();
  sol = VectorXd::Zero(n);
  // initialize or reset iterator
  d = 0;
  rankp = k;
  double rqr = RQR(0);
  double s = s_seq(0);
  // initialize or reset states and covariance matrices
  a1 = VectorXd::Zero(k);
  P1 = MatrixXd::Zero(k, k);
  P1inf = MatrixXd::Identity(k, k);
  Pinf.col(0) = Map<Eigen::VectorXd>(P1inf.data(), k * k);
  while (rankp > 0 && d < n) {
    df1step(y_seg(d), 1, 1 / w_seg(d), T, rqr, a1, P1, P1inf, rankp, vt_b, Ft_b,
            Finf_b, Kt_b, Kinf_b);
    at.col(d + 1) = a1;
    vt(d) = vt_b;
    Ft(d) = Ft_b;
    Finf(d) = Finf_b;
    Kt.col(d) = Kt_b;
    Kinf.col(d) = Kinf_b;
    Pt.col(d + 1) = Map<VectorXd>(P1.data(), k * k);
    Pinf.col(d + 1) = Map<VectorXd>(P1inf.data(), k * k);
    d++;
  }
  for (int i = d; i < n; i++) {
    if (!equal_space) 
        rqr = RQR(i - d);
    f1step(y_seg(i), c(i - d) / s, 1, 1 / w_seg(i), T, rqr, a1, P1,
           vt_b, Ft_b, Kt_b); 
    vt(i) = vt_b;
    Ft(i) = Ft_b;
    Kt.col(i) = Kt_b;
    at.col(i + 1) = a1;
    Pt.col(i + 1) = Map<VectorXd>(P1.data(), k * k);
    // update transition matrix T for next iterate:
    if (!equal_space && i < n - 1) {
      T.row(0) = Dseq.row(i - d + 1);
      s = s_seq(i - d + 1);
    }
  }
  for (int i = n - 1; i >= d; i--) {
    P1 = Map<MatrixXd>(Pt.col(i + 1).data(), k, k);
    sol(i) = at.col(i + 1)(0) - P1.row(0) * r;
    L0.col(0) = Kt.col(i) / Ft(i);
    r1 = r - L0.transpose() * r;
    r1(0) -=  vt(i) / Ft(i); 
    r = T.transpose() * r1;
    // update transition matrix T for next iterate:
    if (!equal_space && i > d)
      T.row(0) = Dseq.row(i - d - 1);
  }
  for (int i = d - 1; i >= 0; i--) {
    P1 = Map<MatrixXd>(Pt.col(i + 1).data(), k, k);
    P1inf = Map<MatrixXd>(Pinf.col(i + 1).data(), k, k);
    a1 = at.col(i + 1);
    sol(i) = a1(0) - P1.row(0) * r - P1inf.row(0) * r1;
    if (i > 0) {
      if (Finf(i) > 0) {
        // simple version w/o mat multiplication:
        L0.col(0) = Kinf.col(i) / Finf(i);
        L1.col(0) = L0.col(0) * Ft(i) / Finf(i);
        L1.col(0) -= Kt.col(i) / Finf(i);
        rtmp = r1 - L0.transpose() * r1 + L1.transpose() * r;
        rtmp(0) -= vt(i) / Finf(i); 
        r1 = T.transpose() * rtmp;
        rtmp = r - L0.transpose() * r;
        r = T.transpose() * rtmp;
      } else {
        L1.col(0) = Kt.col(i) / Ft(i);
        rtmp = r - L1.transpose() * r;
        rtmp(0) -= vt(i) / Ft(i);
        r = T.transpose() * rtmp;
        rtmp = r1 - L1.transpose() * r1;
        r1 = T.transpose() * rtmp;
      }
    }
  }
}

// [[Rcpp::export]]
Eigen::VectorXd linear_single_solve_test(int path_id, bool per_row,
    const Eigen::VectorXd y, const Eigen::ArrayXd weights, 
    int n_row, int by_row, int k,
    const Eigen::VectorXd x_lat, const Eigen::VectorXd x_long, 
    double rho, const Eigen::VectorXd adj_mean) {
  
  LinearSystem linear_system;
  linear_system.construct(y, n_row, by_row, path_id, per_row, weights, x_lat, x_long, k, rho, -1.0);
  Rcpp::Rcout << "Linear system constructed\n";
  VectorXd sol = linear_system.solve(adj_mean);
  Rcpp::Rcout << "Linear system solved\n";
  return sol;
}
