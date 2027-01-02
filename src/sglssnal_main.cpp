#include "gram_cache.h"
#include "group_struct.h"
#include "norm_ops.h"
#include "sglssn_conjgrad.h"
#include <RcppArmadillo.h>
#include <chrono>
#include <iomanip>
using namespace Rcpp;
using namespace arma;
// [[Rcpp::depends(RcppArmadillo)]]

using TimePoint = std::chrono::time_point<std::chrono::system_clock>;
TimePoint time_now() { return std::chrono::system_clock::now(); }
double time_diff(TimePoint end, TimePoint start) {
  auto duration =
      std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
  return duration.count() / 1000.0;
}

int sigma_fun(int iter) {
  if (iter < 10) {
    return 2;
  } else if (iter < 20) {
    return 3;
  } else if (iter < 200) {
    return 3;
  } else {
    return 10;
  }
}

static void print_outer_row(int iter, double primfeas, double dualfeas,
                            double relgap, double primobj, double dualobj,
                            double sigma, double seconds) {
  Rprintf("  %5d  %8.2e  %8.2e  %8.2e  %12.5e  %12.5e  %8.2e  %8.2f\n", iter,
          primfeas, dualfeas, relgap, primobj, dualobj, sigma, seconds);
}

// With `intercept`, solves min 0.5 * ||Ax + x0 * 1 - b||^2 + penalty(x).
// Minimizing over x0 is equivalent to centering the columns of A, which is
// done implicitly so that a sparse A stays sparse. b must already be centered.
template <typename MatType>
List sglssnal_main(const MatType &A, const arma::vec &b, double lam1,
                   double lam2, const GroupStruct &gs, const List &parmain,
                   const arma::vec &y0, const arma::vec &z0,
                   const arma::vec &x0, bool intercept, GramCache &cache) {
  double Lip = as<double>(parmain["Lip"]);
  int maxit = as<int>(parmain["maxit"]);
  bool trace = as<bool>(parmain["trace"]);
  double stoptol = as<double>(parmain["stoptol"]);
  int stopopt = as<int>(parmain["stopopt"]);
  int p = as<int>(parmain["p"]);
  bool stop = false;

  TimePoint tstart = time_now();
  double ttime;

  double sigmaLip = 1 / Lip;

  vec y = y0, z = z0, x = x0;
  if (intercept) {
    // Dual feasibility for the unpenalized intercept is sum(y) = 0, which the
    // Newton steps preserve but a user-supplied y0 need not satisfy.
    y -= mean(y);
  }

  arma::vec Aty = A.t() * y;
  arma::vec Ax = A * x;
  if (intercept) {
    Ax -= mean(Ax);
  }

  arma::vec obj(2);
  obj[0] = 0.5 * sum(square(Ax - b)) + lam2 * group_l2_norm(x, gs) +
           lam1 * norm(x, 1);
  obj[1] = 0;
  double normb = 1 + norm(b, 2);
  double sig = std::max(1 / sqrt(Lip),
                        std::min({1.0, sigmaLip, lam1, 1 / lam1, 1 / lam2}));
  // Starting from a large sigma, a fit can land just inside the tolerance after
  // very few steps, where the slow start from a small sigma would overshoot it.
  // To be as accurate, it may take up to two more steps to get well inside.
  int extra_steps = 0;
  if (parmain.containsElementNamed("sigma_start")) {
    extra_steps = 2;
    sig = std::max(sig, as<double>(parmain["sigma_start"]));
  }
  arma::vec Rp = Ax - b - y;
  arma::vec Rd = Aty + z;
  double primfeas = norm(Rp, 2) / normb;
  double dualfeas = norm(Rd, 2) / (1 + norm(z, 2));
  double maxfeas = std::max(primfeas, dualfeas);
  double relgap =
      std::abs(obj[0] - obj[1]) / (1 + std::abs(obj[0]) + std::abs(obj[1]));

  if (trace) {
    Rprintf("  %5s  %8s  %8s  %8s  %12s  %12s  %8s  %8s\n", "outer", "pinf",
            "dinf", "relgap", "primal", "dual", "sigma", "seconds");
    // Columns of the rows that sglssn_conjgrad() prints.
    Rprintf("    %6s  %12s  %8s  %8s  %8s | %8s  %8s  %6s  %6s | %8s  %6s\n",
            "newton", "objective", "grad", "tol", "dinf", "lin.tol", "lin.res",
            "lin.it", "active", "step", "halved");
    print_outer_row(0, primfeas, dualfeas, relgap, obj[0], obj[1], sig,
                    time_diff(time_now(), tstart));
  }

  List par_ncg;
  par_ncg["tolconst"] = 0.5;
  par_ncg["p"] = p;
  int maxitersub = 10;
  int prim_win = 0;
  int dual_win = 0;

  List ssncgop;
  ssncgop["tol"] = stoptol;
  ssncgop["precond"] = 0;
  ssncgop["printsub"] = trace;

  double sigmamax = 1e6;
  // Lower if an earlier fit ran into rounding errors; see below.
  if (parmain.containsElementNamed("sigma_max")) {
    sigmamax = as<double>(parmain["sigma_max"]);
  }
  double sigmamin = 1e-4;

  List runhist;
  NumericVector primfeas_vec, dualfeas_vec, sigma_vec, primobj_vec, dualobj_vec,
      gap_vec, relgap_vec, ttime_vec, ratio_seq_vec;
  IntegerVector itersub_vec;

  double eta_1 = 0, eta_tmp = 0;
  int final_iter = -1;
  for (int iter = 1; iter <= maxit; ++iter) {
    par_ncg["sigma"] = sig;

    if (dualfeas < 1e-5) {
      maxitersub = std::max(maxitersub, 30);
    } else if (dualfeas < 1e-3) {
      maxitersub = std::max(maxitersub, 30);
    } else if (dualfeas < 1e-1) {
      maxitersub = std::max(maxitersub, 20);
    }
    ssncgop["maxitersub"] = maxitersub;

    List result = sglssn_conjgrad(y, Aty, x, Ax, A, b, lam1, lam2, gs, par_ncg,
                                  ssncgop["printsub"], ssncgop["maxitersub"],
                                  ssncgop["tol"], intercept, cache);
    y = as<arma::vec>(result["y"]);
    z = as<arma::vec>(result["z"]);
    x = as<arma::vec>(result["x"]);
    Ax = as<arma::vec>(result["Ax"]);
    Aty = as<arma::vec>(result["Aty"]);

    par_ncg = result["par"];
    List runhist_ncg = result["runhist"];
    List info_ncg = result["info"];
    int breakyes = as<int>(info_ncg["breakyes"]);

    if (breakyes < 0) {
      par_ncg["tolconst"] =
          std::max(as<double>(par_ncg["tolconst"]) / 1.06, 1e-3);
    }

    Rd = Aty + z;
    double normRd = norm(Rd, 2);
    dualfeas = normRd / (1 + norm(z, 2));
    arma::vec Axb = Ax - b;
    Rp = Axb - y;

    double normRp = norm(Rp, 2);
    primfeas = normRp / normb;

    double lasso = lam2 * group_l2_norm(x, gs) + lam1 * sum(abs(x));
    double dualobj = -sum(square(y)) / 2 - dot(b, y);
    double primobj = sum(square(Axb)) / 2 + lasso;

    double gap = primobj - dualobj;
    relgap = std::abs(gap) / (1 + std::abs(primobj) + std::abs(dualobj));

    if (stopopt == 1) {
      stop = std::max(dualfeas, relgap) < stoptol;
    } else if (stopopt == 2) {
      eta_tmp = std::max(dualfeas, primfeas);
      if (eta_tmp < stoptol) {
        eta_1 = norm(x - proximal_combo(x + z, lam1, lam2, gs), 2) /
                (1 + norm(x, 2));
        stop = eta_1 < stoptol;
      }
    } else if (stopopt == 3) {
      stop = (dualfeas < stoptol) && (relgap < stoptol);
    } else if (stopopt == 4) {
      stop = (dualfeas < stoptol) && (gap < stoptol * sum(square(b)));
    }

    if (stop && extra_steps > 0 && iter < maxit &&
        std::max(dualfeas, primfeas) > stoptol / 3) {
      stop = false;
      extra_steps--;
    }

    ttime = time_diff(time_now(), tstart);
    primfeas_vec.push_back(primfeas);
    dualfeas_vec.push_back(dualfeas);
    sigma_vec.push_back(sig);
    primobj_vec.push_back(primobj);
    dualobj_vec.push_back(dualobj);
    gap_vec.push_back(gap);
    relgap_vec.push_back(relgap);
    ttime_vec.push_back(ttime);
    itersub_vec.push_back(as<int>(info_ncg["itersub"]));

    if (trace) {
      print_outer_row(iter, primfeas, dualfeas, relgap, primobj, dualobj, sig,
                      ttime);
    }

    if (stop || (iter == maxit)) {
      std::string termination = stop ? "converged" : "maximum iteration reached";
      runhist["termination"] = termination;
      runhist["iter"] = iter;
      obj[0] = primobj;
      obj[1] = dualobj;
      final_iter = iter;
      break;
    }

    double ratio = primfeas / (dualfeas + datum::eps);
    ratio_seq_vec.push_back(ratio);

    if (ratio < 1) {
      prim_win++;
    } else {
      dual_win++;
    }

    int sigma_update_iter = sigma_fun(iter);
    double sigmascale = 1.0;
    double av_findstep = as<double>(runhist_ncg["av_findstep"]);
    if (primfeas > 100 * stoptol) {
      if (av_findstep > 5) {
        sigmascale = sqrt(3);
      } else {
        sigmascale = 3;
      }
    } else {
      if (av_findstep > 5) {
        sigmascale = sqrt(5);
      } else {
        sigmascale = 5;
      }
    }

    if ((iter % sigma_update_iter == 0) && breakyes < 0) {
      if (prim_win > std::max(1.0, 1.2 * dual_win)) {
        prim_win = 0;
        sig = std::min(sigmamax, sig * sigmascale);
      } else if (dual_win > std::max(1.0, 1.2 * prim_win)) {
        dual_win = 0;
        sig = std::max(sigmamin, sig / sigmascale);
      }
    } else if (breakyes >= 0 && dualfeas < stoptol && primfeas > dualfeas) {
      // Rounding errors in x, and so in primfeas, grow in proportion to sigma.
      // Here they keep the Newton loop from reaching its tolerance, which only a
      // smaller sigma allows.
      prim_win = dual_win = 0;
      sig = std::max(sigmamin, sig / sigmascale);
      sigmamax = sig;
    }
  }
  double eta =
      norm(x - proximal_combo(x + z, lam1, lam2, gs), 2) / (1 + norm(x, 2));
  runhist["primfeas"] = primfeas_vec;
  runhist["dualfeas"] = dualfeas_vec;
  runhist["sigma"] = sigma_vec;
  runhist["primobj"] = primobj_vec;
  runhist["dualobj"] = dualobj_vec;
  runhist["gap"] = gap_vec;
  runhist["relgap"] = relgap_vec;
  runhist["ttime"] = ttime_vec;
  runhist["ratio_seq"] = ratio_seq_vec;
  runhist["itersub"] = itersub_vec;

  double intercept_term = 0.0;
  if (intercept) {
    intercept_term = -mean(vec(A * x));
  }

  List info;

  if (stopopt == 2) {
    double kktres = std::max(eta_tmp, eta_1);
    runhist["kktres"] = kktres;
    info["kktres"] = kktres;
  }

  info["sigma"] = sig;
  info["sigma_max"] = sigmamax;
  info["matrix_free"] = par_ncg.containsElementNamed("matrix_free");
  info["maxfeas"] = maxfeas;
  info["iter"] = final_iter;
  info["ttime"] = ttime;
  info["termination"] = runhist["termination"];
  info["relgap"] = relgap;
  info["msg"] = runhist["termination"];
  info["eta"] = eta;

  return List::create(Named("y") = y, Named("z") = z, Named("x") = x,
                      Named("Ax") = Ax, Named("obj") = obj, Named("info") = info,
                      Named("runhist") = runhist,
                      Named("intercept") = intercept_term);
}

// Explicit instantiations
template List sglssnal_main<sp_mat>(const sp_mat &A, const vec &b, double lam1,
                                    double lam2, const GroupStruct &gs,
                                    const List &parmain, const vec &y0,
                                    const vec &z0, const vec &x0,
                                    bool intercept, GramCache &cache);

template List sglssnal_main<mat>(const mat &A, const vec &b, double lam1,
                                 double lam2, const GroupStruct &gs,
                                 const List &parmain, const vec &y0,
                                 const vec &z0, const vec &x0, bool intercept,
                                 GramCache &cache);

// An empty cache to pass to every fit that uses the same A.
// [[Rcpp::export]]
SEXP new_gram_cache() { return XPtr<GramCache>(new GramCache()); }

// [[Rcpp::export]]
List sglssnal_main_interface(const arma::sp_mat &A, const arma::vec &b,
                             double lam1, double lam2, const List &gs_list,
                             const List &parmain, const arma::vec &y0,
                             const arma::vec &z0, const arma::vec &x0,
                             bool intercept, SEXP cache) {
  GroupStruct gs(gs_list);

  return sglssnal_main(A, b, lam1, lam2, gs, parmain, y0, z0, x0, intercept,
                       *XPtr<GramCache>(cache));
}

// [[Rcpp::export]]
List sglssnal_main_interface_dense(const arma::mat &A, const arma::vec &b,
                                   double lam1, double lam2,
                                   const List &gs_list, const List &parmain,
                                   const arma::vec &y0, const arma::vec &z0,
                                   const arma::vec &x0, bool intercept,
                                   SEXP cache) {
  GroupStruct gs(gs_list);

  return sglssnal_main(A, b, lam1, lam2, gs, parmain, y0, z0, x0, intercept,
                       *XPtr<GramCache>(cache));
}