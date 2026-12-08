# Plots for trajectory_space_lgcp.R (sourced by trajectory_space_lgcp.R, not run on its own)
#
# Author: paolapolanco
# Input : results passed from trajectory_space_lgcp.R to make_plots()
# Output: figures in the OUTPUT folder of trajectory_space_lgcp.R

png_open <- function(name, w = 1400, h = 650) {
  png(file.path(OUTPUT, paste0(name, ".png")), width = w, height = h, res = 130)
}

heat <- function(a_mid, p_mid, values, main, zlim = NULL, col = hcl.colors(60, "Purples", rev = TRUE)) {
  z <- matrix(values, nrow = length(a_mid), ncol = length(p_mid))
  if (is.null(zlim)) zlim <- range(z, finite = TRUE)
  image(a_mid, p_mid, z, col = col, zlim = zlim, main = main,
        xlab = expression(alpha ~ "[degrees]"), ylab = "p [km]", xlim = c(0, 180))
  rect(0, -R_KM, 180, R_KM, border = "red", lwd = 2)
  invisible(zlim)
}

colour_bar <- function(zlim, label, col = hcl.colors(60, "Purples", rev = TRUE)) {
  usr <- par("usr")
  x0 <- usr[2] + 0.02 * diff(usr[1:2]); x1 <- x0 + 0.03 * diff(usr[1:2])
  y <- seq(usr[3], usr[4], length.out = length(col) + 1)
  rect(x0, y[-length(y)], x1, y[-1], col = col, border = NA, xpd = TRUE)
  text(x1, usr[4], sprintf("%.3g", zlim[2]), pos = 4, xpd = TRUE, cex = .7)
  text(x1, usr[3], sprintf("%.3g", zlim[1]), pos = 4, xpd = TRUE, cex = .7)
  text(x1, mean(usr[3:4]), label, pos = 4, xpd = TRUE, cex = .7, srt = 90)
}

add_points <- function(alpha_deg, p_km) {
  points(alpha_deg, p_km, pch = 21, bg = "deepskyblue", col = "black", cex = .7)
}

plot_mesh <- function(mesh, theta, pts_uv) {
  png_open("03a_mesh", 1100, 900)
  plot(mesh, main = "Mesh over Theta (model units: u = alpha / 10, v = p)")
  plot(st_geometry(theta), add = TRUE, border = "red", lwd = 2)
  points(pts_uv$u, pts_uv$v, pch = 16, col = "deepskyblue", cex = .7)
  dev.off()
}

plot_intensity <- function(grid_df, quadrats, alpha_deg, p_km) {
  png_open("03b_intensity_step4_vs_lgcp")
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 5.5))
  zlim <- range(c(quadrats$lambda_hat, grid_df$lambda_mean))
  a4 <- sort(unique(quadrats$alpha_from_deg)); p4 <- sort(unique(quadrats$p_from_km))
  da <- diff(a4)[1]; dp <- diff(p4)[1]
  s4 <- quadrats[order(quadrats$p_from_km, quadrats$alpha_from_deg), ]
  heat(a4 + da / 2, p4 + dp / 2, s4$lambda_hat, zlim = zlim,
       main = expression("Quadrat grid: " * hat(lambda)[i] == n[i] / "|" * B[i] * "|"))
  add_points(alpha_deg, p_km)
  colour_bar(zlim, "per deg*km")
  heat(unique(grid_df$alpha_deg), unique(grid_df$p_km), grid_df$lambda_mean, zlim = zlim,
       main = expression("LGCP:  E[" * lambda(l) * " | x]"))
  add_points(alpha_deg, p_km)
  colour_bar(zlim, "per deg*km")
  dev.off()
}

plot_uncertainty <- function(grid_df, alpha_deg, p_km) {
  png_open("03c_uncertainty")
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 5.5))
  zl <- heat(unique(grid_df$alpha_deg), unique(grid_df$p_km), grid_df$Z_sd,
             col = hcl.colors(60, "Oranges", rev = TRUE),
             main = expression("Posterior sd of Z(l):  s(l)"))
  add_points(alpha_deg, p_km)
  colour_bar(zl, "s(l)", col = hcl.colors(60, "Oranges", rev = TRUE))
  width <- grid_df$lambda_q975 - grid_df$lambda_q025
  zl <- heat(unique(grid_df$alpha_deg), unique(grid_df$p_km), width,
             col = hcl.colors(60, "Oranges", rev = TRUE),
             main = expression("Width of 95% interval of " * lambda(l)))
  add_points(alpha_deg, p_km)
  colour_bar(zl, "per deg*km", col = hcl.colors(60, "Oranges", rev = TRUE))
  dev.off()
}

plot_hyperparameters <- function(fit) {
  png_open("03d_hyperparameters", 1300, 550)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  mr <- fit$marginals.hyperpar[["Range for field"]]
  ms <- fit$marginals.hyperpar[["Stdev for field"]]
  plot(inla.smarginal(mr), type = "l", lwd = 2, col = "purple",
       xlab = expression("range " * beta * "  (model units: 1 = 1 km = 10 deg)"),
       ylab = "posterior density", main = expression("Posterior of the range " * beta))
  abline(v = BETA0, lty = 2); mtext(sprintf("prior: P(beta < %g) = %g", BETA0, P_BETA), cex = .8)
  plot(inla.smarginal(ms), type = "l", lwd = 2, col = "purple",
       xlab = expression(sigma[u]), ylab = "posterior density",
       main = expression("Posterior of " * sigma[u]))
  abline(v = SIGMA0, lty = 2); mtext(sprintf("prior: P(sigma_u > %g) = %g", SIGMA0, P_SIGMA), cex = .8)
  dev.off()
}

plot_lognormal_check <- function(grid_df) {
  png_open("03e_lognormal_check", 750, 700)
  par(mar = c(4.5, 4.5, 3, 1))
  plot(grid_df$lognormal, grid_df$lambda_mean, log = "xy", pch = 16, cex = .5,
       col = adjustcolor("purple", .5),
       xlab = expression(exp(m(l) + s(l)^2 / 2) ~ "(formula, Block 5.3)"),
       ylab = expression("E[" * lambda(l) * " | x]  (sampling)"),
       main = "Lognormal mean: formula vs posterior samples")
  abline(0, 1, lty = 2)
  dev.off()
}

make_plots <- function(mesh, theta, pts_uv, grid_df, quadrats, alpha_deg, p_km, fit) {
  plot_mesh(mesh, theta, pts_uv)                      # 03a_mesh
  plot_intensity(grid_df, quadrats, alpha_deg, p_km)  # 03b_intensity_step4_vs_lgcp
  plot_uncertainty(grid_df, alpha_deg, p_km)          # 03c_uncertainty
  plot_hyperparameters(fit)                           # 03d_hyperparameters
  plot_lognormal_check(grid_df)                       # 03e_lognormal_check
}
