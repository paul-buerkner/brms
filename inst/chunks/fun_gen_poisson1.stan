  /* reject (mu, sigma) violating Consul's conditions
   * lambda >= max(-1, -theta / 4) of the generalized Poisson (GP-1)
   * Args:
   *   mu: positive mean parameter
   *   sigma: positive dispersion parameter
   */
  void gen_poisson1_check_consul(real mu, real sigma) {
    if (sigma < 0.5 || mu + 4 * (sigma - 1) <= 0) {
      reject("gen_poisson1: mu = ", mu, " and sigma = ", sigma,
             " but sigma must satisfy sigma >= 0.5 and, if mu < 4, ",
             "sigma > 1 - mu / 4.");
    }
  }
  /* generalized Poisson (GP-1) log-PMF for a single response
   * mean-dispersion parameterization: E(y) = mu, Var(y) = mu * sigma^2
   * maps to Consul's GP(theta, lambda) via
   *   theta = mu / sigma, lambda = 1 - 1 / sigma
   * sigma < 1 implies underdispersion with a truncated support
   * following Consul, PMF is not renormalized over the truncated support
   * and lambda >= max(-1, -theta / 4) is required
   * Args:
   *   y: the response value
   *   mu: positive mean parameter
   *   sigma: positive dispersion parameter
   * Returns:
   *   a scalar to be added to the log posterior
   */
  real gen_poisson1_lpmf(int y, real mu, real sigma) {
    real theta = mu / sigma;
    real lambda = (sigma - 1) / sigma;
    real z = theta + lambda * y;
    gen_poisson1_check_consul(mu, sigma);
    if (z <= 0) {
      reject("gen_poisson1: y = ", y, " is outside the truncated support ",
             "implied by mu = ", mu, " and sigma = ", sigma, ". ",
             "For sigma < 1 (underdispersion), y must satisfy ",
             "y < mu / (1 - sigma).");
    }
    return log(theta) + (y - 1) * log(z) - z - lgamma(y + 1);
  }
  /* generalized Poisson (GP-1) log-CDF for a single response
   * the unrenormalized PMF may sum to slightly more than 1 and we do not
   * cap it so differences of log-CDFs stay finite near the end of the support
   * Args:
   *   y: a quantile
   *   mu: positive mean parameter
   *   sigma: positive dispersion parameter
   * Returns:
   *   log(P(Y <= y))
   */
  real gen_poisson1_lcdf(int y, real mu, real sigma) {
    if (y < 0) {
      return negative_infinity();
    }
    real theta = mu / sigma;
    real lambda = (sigma - 1) / sigma;
    vector[y + 1] lp;
    int n = 0;
    for (k in 0:y) {
      // the support ends at the first k with theta + lambda * k <= 0
      if (theta + lambda * k <= 0) {
        break;
      }
      n += 1;
      lp[n] = gen_poisson1_lpmf(k | mu, sigma);
    }
    return log_sum_exp(lp[1:n]);
  }
  /* upper tail P(Y > y) of the generalized Poisson (GP-1) distribution
   * summed with at most M terms; above the mode, the ratios of successive
   * terms decrease if lambda < 0 and otherwise first decrease and then
   * increase towards lambda * exp(1 - lambda) from below, so r, the larger
   * of the current and the limiting ratio, bounds all later ratios:
   * after a term a, the omitted mass is at most a * r / (1 - r)
   * Returns:
   *   the log of the sum, or NaN if it did not converge within M terms
   */
  real gen_poisson1_upper_sum(int y, real mu, real sigma, int M) {
    real theta = mu / sigma;
    real lambda = (sigma - 1) / sigma;
    real log_theta = log(theta);
    real lr_inf = lambda > 0 ? log(lambda) + 1 - lambda : negative_infinity();
    int k = y + 1;
    real z = theta + lambda * k;
    real lt;
    real total;
    if (z <= 0) {
      return negative_infinity();
    }
    lt = log_theta + (k - 1) * log(z) - z - lgamma(k + 1);
    total = lt;
    for (step in 1:M) {
      real lt_next;
      real lr;
      real r;
      z = theta + lambda * (k + 1);
      if (z <= 0) {
        return total;
      }
      lt_next = log_theta + k * log(z) - z - lgamma(k + 2);
      lr = lt_next - lt;
      r = fmax(lr, lr_inf);
      if (r < 0 && lt + r - log1m_exp(r) <= log(1e-12) + total) {
        return total;
      }
      lt = lt_next;
      k += 1;
      total = log_sum_exp(total, lt);
    }
    return not_a_number();
  }
  /* generalized Poisson (GP-1) log-CCDF for a single response: direct sum
   * over k > y for short supports and small tails, else log1m_exp(lcdf)
   * Args:
   *   y: a quantile
   *   mu: positive mean parameter
   *   sigma: positive dispersion parameter
   * Returns:
   *   log(P(Y > y))
   */
  real gen_poisson1_lccdf(int y, real mu, real sigma) {
    real theta = mu / sigma;
    real lambda = (sigma - 1) / sigma;
    real lcdf;
    real upper_sum;
    // the whole support lies above y
    if (y < 0) {
      return 0;
    }
    // direct sum if ymax <= 40: here the PMF's sum can be off 1 by up to ~4e-3,
    // so the complement can be wrong, but larger ymax becomes costly
    if (sigma < 1 && theta + lambda * 41 <= 0) {
      gen_poisson1_check_consul(mu, sigma);
      return gen_poisson1_upper_sum(y, mu, sigma, 40);
    }
    // complement approach used from here on (except direct sum in small tails)
    lcdf = gen_poisson1_lcdf(y | mu, sigma);
    // a tail of at least 1e-4 keeps its log error below ~1e-10; a NaN lcdf
    // also lands here and stays NaN
    if (!(lcdf > log1m(1e-4))) {
      return log1m_exp(lcdf);
    }
    // the limiting term ratio lambda * exp(1 - lambda) predicts over 1000
    // terms; the infinite support sums to 1, so cap rounding at 0
    if (lambda > 0) {
      real lr_inf = log(lambda) + 1 - lambda;
      if (!(lr_inf < 0)
          || !((log(1e-12) + log1m_exp(lr_inf)) / lr_inf <= 1000)) {
        return log1m_exp(fmin(lcdf, 0));
      }
    }
    upper_sum = gen_poisson1_upper_sum(y, mu, sigma, 1000);
    // the direct sum did not converge within 1000 terms
    if (is_nan(upper_sum)) {
      return log1m_exp(fmin(lcdf, 0));
    }
    // direct sum: accurate for tails below 1e-4 (where the complement isn't)
    return upper_sum;
  }
