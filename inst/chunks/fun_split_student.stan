  /* first absolute moment E(|T|) of the standard Student-t distribution
   * Args:
   *   nu: degrees of freedom parameter (> 1)
   */
  real fs_abs_mean(real nu) {
    return 2 * sqrt(nu) * exp(lgamma((nu + 1) / 2) - lgamma(nu / 2)) / ((nu - 1) * sqrt(pi()));
  }

  /* standard deviation of the split normal distribution with unit scale
   * Args:
   *   alpha: skewness parameter
   */
  real split_s_k(real alpha) {
    real k = exp(alpha);
    return sqrt((square(k) + 1 / square(k) - 1) - (2 / pi()) * square(k - 1 / k));
  }

  /* mode of the split Student-t distribution
   * Args:
   *   mu: mean parameter
   *   sigma: positive scale parameter
   *   alpha: skewness parameter
   *   nu: degrees of freedom parameter (> 1)
   */
  real split_student_mode(real mu, real sigma, real alpha, real nu) {
    real k = exp(alpha);
    real omega = sigma / split_s_k(alpha);
    return mu - omega * (k - 1 / k) * fs_abs_mean(nu);
  }

  /* split Student-t log-PDF for a single response
   * Args:
   *   y: the response value
   *   mu: mean parameter
   *   sigma: positive scale parameter
   *   alpha: skewness parameter
   *   nu: degrees of freedom parameter (> 1)
   * Returns:
   *   a scalar to be added to the log posterior
   */
  real split_student_lpdf(real y, real mu, real sigma, real alpha, real nu) {
    real k = exp(alpha);
    real omega = sigma / split_s_k(alpha);
    real m = split_student_mode(mu, sigma, alpha, nu);
    real z = (y - m) / omega;
    real u = z >= 0 ? (z / k) : (k * z);
    return log(2.0) - log(omega) - log(k + 1 / k) + student_t_lpdf(u | nu, 0, 1);
  }

  /* split Student-t log-CDF for a single quantile
   * Args:
   *   y: a quantile
   *   mu: mean parameter
   *   sigma: positive scale parameter
   *   alpha: skewness parameter
   *   nu: degrees of freedom parameter (> 1)
   * Returns:
   *   a scalar to be added to the log posterior
   */
  real split_student_lcdf(real y, real mu, real sigma, real alpha, real nu) {
    real k = exp(alpha);
    real omega = sigma / split_s_k(alpha);
    real m = split_student_mode(mu, sigma, alpha, nu);
    real z = (y - m) / omega;
    real w_left  = 2.0 / (1.0 + square(k));
    real w_right = 2.0 * square(k) / (1.0 + square(k));

    if (z < 0) {
      return log(w_left) + student_t_lcdf(k * z | nu, 0, 1);
    } else {
      real u = z / k;
      // the gradient of student_t_lccdf is not finite at exactly zero
      real log_1m_T = (u == 0) ? log(0.5) - 2 * u * exp(student_t_lpdf(0 | nu, 0, 1))
                               : student_t_lccdf(u | nu, 0, 1);
      return log1m(w_right * exp(log_1m_T));
    }
  }

  /* split Student-t log-CCDF for a single quantile
   * Args:
   *   y: a quantile
   *   mu: mean parameter
   *   sigma: positive scale parameter
   *   alpha: skewness parameter
   *   nu: degrees of freedom parameter (> 1)
   * Returns:
   *   a scalar to be added to the log posterior
   */
  real split_student_lccdf(real y, real mu, real sigma, real alpha, real nu) {
    real k = exp(alpha);
    real omega = sigma / split_s_k(alpha);
    real m = split_student_mode(mu, sigma, alpha, nu);
    real z = (y - m) / omega;
    real w_left  = 2.0 / (1.0 + square(k));
    real w_right = 2.0 * square(k) / (1.0 + square(k));

    if (z >= 0) {
      real u = z / k;
      // the gradient of student_t_lccdf is not finite at exactly zero
      real log_1m_T = (u == 0) ? log(0.5) - 2 * u * exp(student_t_lpdf(0 | nu, 0, 1))
                               : student_t_lccdf(u | nu, 0, 1);
      return log(w_right) + log_1m_T;
    } else {
      return log1m(w_left * exp(student_t_lcdf(k * z | nu, 0, 1)));
    }
  }
