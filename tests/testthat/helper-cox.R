# reference functions for the tests of cox models

# cumulative baseline hazard of a cox model with the tail rule written out
# @param t vector of times
# @param sb vector of spline coefficients or a matrix of spline coefficients
#   with one row per time
# @param basis M-spline basis matrix of the baseline hazard
# @param tail rule after the upper boundary knot
# @return a vector with one value per time
cbhaz_cox_ref <- function(t, sb, basis, tail) {
  upper_knot <- attr(basis, "Boundary.knots")[2]
  if (!is.matrix(sb)) {
    sb <- matrix(sb, nrow = length(t), ncol = length(sb), byrow = TRUE)
  }
  Zcbhaz <- brms:::bhaz_basis_matrix(
    pmin(t, upper_knot), integrate = TRUE, basis = basis
  )
  out <- rowSums(Zcbhaz * sb)
  Zbhaz_knot <- brms:::bhaz_basis_matrix(upper_knot, basis = basis)
  Zcbhaz_knot <- brms:::bhaz_basis_matrix(
    upper_knot, integrate = TRUE, basis = basis
  )
  h_knot <- as.vector(tcrossprod(sb, Zbhaz_knot))
  H_knot <- as.vector(tcrossprod(sb, Zcbhaz_knot))
  after <- t > upper_knot
  if (tail == "constant") {
    out_after <- H_knot + h_knot * (t - upper_knot)
  } else {
    out_after <- H_knot * (t / upper_knot)^(upper_knot * h_knot / H_knot)
  }
  out[after] <- out_after[after]
  out
}
