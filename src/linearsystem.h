#ifndef LINEARSYSTEM_H
#define LINEARSYSTEM_H

// [[Rcpp::depends(RcppEigen)]]

/**
 * Implementation of linear system solve using Sparse QR, tridiagonal, or
 * other updates (e.g., Kalman Filter-based).
 *
 * Encapsulating all approaches to solving the linear system in the theta
 * update allows a single ADMM routine to be written (rather than
 * several separate routines, one for each solver).
 *
 */
class LinearSystem {
  public:
    void construct(const Eigen::VectorXd&, int, bool, int, bool, const Eigen::ArrayXd&, 
        const Eigen::VectorXd&, const Eigen::VectorXd&, int, double, double);
    Eigen::VectorXd solve(const Eigen::VectorXd&);
    void kf_init(int, int, double, const Eigen::MatrixXd&, const Eigen::VectorXd&);
    void kf_iter(const Eigen::VectorXd&, Eigen::VectorXd&);
  private:
    int d, rankp;
    double vt_b, Ft_b, Finf_b;
    Eigen::VectorXd RQR, a1, vt, Ft, Finf, Kt_b, Kinf_b, r,  r1, rtmp;
    Eigen::MatrixXd T, at, P1, Pt, P1inf, Pinf, Kt, Kinf, L0, L1, Ptemp;
    Eigen::VectorXd y_seg, w_seg, s_seq;
    Eigen::MatrixXd Dseq;
    bool equal_space = false;
};
Eigen::VectorXd linear_single_solve_test(int path_id, bool per_row,
    const Eigen::VectorXd y, const Eigen::ArrayXd weights, 
    int n_row, int by_row, int k,
    const Eigen::VectorXd x_lat, const Eigen::VectorXd x_long, 
    double rho, const Eigen::VectorXd adj_mean);

#endif
