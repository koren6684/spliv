# A panel with two-way fixed effects, an endogenous treatment and coordinates
make_panel <- function(units = 60, years = 8, seed = 1) {
  set.seed(seed)
  n <- units * years
  d <- data.frame(unit = rep(seq_len(units), each = years), year = rep(seq_len(years), units))
  d$region <- (d$unit - 1) %/% 6
  d$lat <- runif(units, -10, 10)[d$unit]
  d$lon <- runif(units, 10, 30)[d$unit]
  d$remote <- runif(units)[d$unit]
  unit_effect <- rnorm(units)[d$unit]
  year_effect <- rnorm(years)[d$year]
  d$w <- rnorm(n) + 0.3 * unit_effect
  d$z <- rnorm(n, sd = 1 + (d$unit > units / 2)) + 0.4 * year_effect + 0.3 * d$w
  d$z2 <- rnorm(n)
  shock <- rnorm(n)
  d$x <- 0.6 * d$z + 0.4 * d$z2 + 0.3 * d$w + unit_effect + year_effect + shock + rnorm(n)
  d$y <- 0.8 * d$x + 0.2 * d$w + unit_effect + year_effect + shock + rnorm(n)
  d
}

# 2SLS interval from fixest after taking a direct effect out of the outcome
refit <- function(d, direct, vcov = "hetero") {
  d$adjusted <- d$y - direct
  m <- fixest::feols(adjusted ~ w | unit + year | x ~ z, d, vcov = vcov, notes = FALSE)
  unname(coef(m)["fit_x"] + c(-1, 1) * qnorm(0.975) * fixest::se(m)["fit_x"])
}

interval <- function(fit) unlist(fit$estimates[1, c("conf.low", "conf.high")], use.names = FALSE)

# The instrument net of the control and fixed effects
net_instrument <- function(d) as.numeric(resid(fixest::feols(z ~ w | unit + year, d)))
