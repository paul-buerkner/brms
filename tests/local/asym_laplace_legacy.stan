  // Former brms likelihood for the local comparison.
  /** @brief Calculate the quantile loss.
   * @param y Centred and scaled response.
   * @param quantile Probability of the fitted quantile.
   * @return Loss for one response.
   */
   real rho_quantile(real y, real quantile) {
     if (y < 0) {
       return y * (quantile - 1);
     } else {
       return y * quantile;
     }
   }
  /** @brief Calculate the former asymmetric Laplace log density.
   * @param y Response value.
   * @param mu Location of the fitted quantile.
   * @param sigma Positive scale on the brms scale.
   * @param quantile Probability of the fitted quantile.
   * @return Log density at y.
   */
   real asym_laplace_lpdf(real y, real mu, real sigma, real quantile) {
     return log(quantile * (1 - quantile)) -
            log(sigma) -
            rho_quantile((y - mu) / sigma, quantile);
   }
  /** @brief Calculate the former asymmetric Laplace log lower-tail probability.
   * @param y Response limit.
   * @param mu Location of the fitted quantile.
   * @param sigma Positive scale on the brms scale.
   * @param quantile Probability of the fitted quantile.
   * @return Log probability of a response at or below y.
   */
   real asym_laplace_lcdf(real y, real mu, real sigma, real quantile) {
     if (y < mu) {
       return log(quantile) + (1 - quantile) * (y - mu) / sigma;
     } else {
       return log1m((1 - quantile) * exp(-quantile * (y - mu) / sigma));
     }
   }
  /** @brief Calculate the former asymmetric Laplace log upper-tail probability.
   * @param y Response limit.
   * @param mu Location of the fitted quantile.
   * @param sigma Positive scale on the brms scale.
   * @param quantile Probability of the fitted quantile.
   * @return Log probability of a response above y.
   */
   real asym_laplace_lccdf(real y, real mu, real sigma, real quantile) {
     if (y < mu) {
       return log1m(quantile * exp((1 - quantile) * (y - mu) / sigma));
     } else {
       return log1m(quantile) - quantile * (y - mu) / sigma;
     }
   }
