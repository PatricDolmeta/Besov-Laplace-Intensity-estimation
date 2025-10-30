#################### LOAD LIBRARIES #######################################

library(spatstat)
library(MASS)
library(ggplot2)
library(plotly)
library(zeallot)
library(fourPNO)
library(fMultivar)
library(akima)
library(sn)
library(Matrix)
library(profvis)
library(kernlab)
library(mvtnorm)
library(xtable)
library(pracma)
library(patchwork)
library(viridis)
library(scico)
library(RColorBrewer)
library(pals)
library(tictoc)
library(waveslim)
library(wavethresh)

#################### DEFINITION OF OBSERVATION WINDOW AND COVARIATE PROCESS GENERATION ##############

# define observation window as owin object  
window <- owin(xrange = c(0,24), yrange = c(0,24))

# define grid for covariate process evaluation on center of each pixels 
grid_points <- gridcentres(window, nx = 50, ny = 50)

# pairwise distance between points in the grid
distance_matrix <- pairdist(grid_points, squared = TRUE)

# covariance function
exponential_cov <- function(d, length_scale = 1, sigma_2 = 1) {
  sigma_2 * exp(-d / (2 * length_scale))
}

# covariance matrix of the GP generating the covariate process, discretized over the grid
Cov <- exponential_cov(distance_matrix, length_scale = 0.5, sigma_2 = 1) + 1e-10 * diag(1,length(grid_points$x))
Chol <- Matrix::chol(Cov)
plot(im(Cov[dim(Cov)[1]:1,]))

# mean function 
mu = rep(0, length(grid_points$x))

# Covariate process Z_1 
dim = length(grid_points$x)
covariate_process <- as.vector(rnorm(n = dim, mean = 0, sd = 1) %*% Chol)
covariate_process <- pnorm((covariate_process - mean(covariate_process))/sd(covariate_process))
covariate_process <- im(matrix(covariate_process, sqrt(dim), sqrt(dim))[sqrt(dim):1,],
                          xrange = window$xrange, yrange = window$yrange)
plot(covariate_process)
#################### UNIVARIATE INTENSITY FUNCTIONS #############################

# Choose among next functions 
# negative exponential
{
  rho <- function(z){
    100/2.34 * exp(3*(1-z)-1)
  }
  integral(rho, 0 ,1)
}
# skew normal bump 
{
  rho <- function(z){
    100 * dsn(z, xi = 0.8, omega = 0.3, alpha = -5)
  }
  integral(rho, 0 ,1)
}
# negative/positive deviation from plateau
{ 
  smootherstep <- function(x) {
    x <- pmin(pmax(x, 0), 1)
    6*x^5 - 15*x^4 + 10*x^3
  }
  
  # periodic distance on [0,1] from center c
  periodic_dist <- function(z, c) {
    d <- abs(((z - c + 0.5) %% 1) - 0.5)
    d
  }
  
  # plateau builder: returns value in [0,1]; ~=1 near center, ~=0 outside
  plateau <- function(z, center = 0.5, width = 0.1) {
    # width = full plateau width (value ~1 for |d| <= width/2)
    d <- periodic_dist(z, center)
    t <- d / (width/2)       # normalized distance:
    1 - smootherstep(t)      # = 1 when d=0, ->0 as d >= width/2
  }
  
  # final function: baseline 5, min plateau at 1/4 => 0, max plateau at 3/4 => 15
  rho <- function(z, width = 3/8) {
    # ensure z in [0,1] (vectorized)
    z <- z %% 1
    baseline <- 100
    # bump amplitudes:
    amp_max <- baseline   # +10
    amp_min <- baseline   # 5 (we will subtract this plateau to reach 0)
    baseline + amp_max * plateau(z, center = 3/4, width = width) -
      amp_min * plateau(z, center = 1/4, width = width)
  }
  integral(rho, 0 ,1)
}
# V shaped 1.75 sobolev regular function (SAVVA 113)
{ 
  theta <- function(l){
    l^(-2.25) *sin(10*l)
  }
  orth_basis <- function(l,x){
    sqrt(2) * sin(pi * outer(l, x, `*`))
  }
  rho <- function(x){
    100/0.43 * (1 + 1.1*(theta(seq(1:200)) %*% orth_basis(seq(1:200), x))[1,])
  }
  integral(rho, 0 ,1)
  rho_star = 250
}
# tau shaped 1 sobolev regular function (SAVVA 117)
{ 
  theta <- function(l){
    l^(-3/2) *sin(l)
  }
  orth_basis <- function(l,x){
    sqrt(2) * cos(pi * outer((l-0.5), x, `*`))
  }
  rho <- function(x){
    0.01 + 100/0.672 * (theta(seq(1:300)) %*% orth_basis(seq(1:300), x))[1,]
  }
  integral(rho, 0, 1)
}
# Block function Savva 116
{
  K_j <- function(t){
    (1 + sign(t))/2
    }
  t_j = c(0.1,0.15,0.25,0.40,0.71,0.81) #c(0.1,0.13,0.15,0.23,0.25,0.40,0.44,0.65,0.76,0.78,0.81)
  h_j = c(3,-4,3.1,-2.2,3.1,-3) # c(4,-5,3,-4,5,-4.2,2.1,4.3,-3.1,2.1,-4.2)
  rho <- function(x){
    100/1.644 * (1.01 + h_j %*% K_j(mapply(function(x){x - t_j}, x)))[1,]
  }
  integral(rho, 0, 1)
}
# Spike function Savva 116
{
  K_j <- function(t){
    (1 + abs(t))^(-4)
  }
  t_j = c(0.1,0.13,0.15,0.23,0.25,0.40,0.44,0.65,0.76,0.78,0.81)
  h_j = c(4,5,3,4,5,4.2,2.1,4.3,3.1,5.1,4.2)
  w_j = c(0.5,0.5,0.6,1,1,3,1,1,0.5,0.8,0.5)/100
  rho <- function(x){
    100/0.28 * (h_j %*% K_j(mapply(function(x){(x - t_j)/w_j}, x)))[1,]
  }
  integral(rho, 0, 1)
}
# HeaviSine
{
  rho <- function(x){
    100/5.16*(6 + 4*sin(4*pi*x) - sign(x - 0.3) - sign(0.72 - x))
  }
  integral(rho, 0, 1)
}
# Doppler
{
  epsilon = 0.05
  rho <- function(x){
    100/0.548 * (0.5 + (x*(1-x))^(1/2) * sin(2 * pi * (1 + epsilon)/(x + epsilon)))
  }
  integral(rho, 0, 1)
}

# plot of true intensity 
plot(seq(0, 1, length.out = 512), 
     rho(seq(0, 1, length.out = 512)), 
     type ="l", main = "True intensity function rho", ylab = "intensity", xlab = "covariate values")


#################### POINT PATTERN GENERATION #########################

loc <- rpoispp(lambda = eval.im(rho(covariate_process)), win= window, nsim = 1)
# loc_complete <- do.call(superimpose, loc)
# loc <- unmark(loc_complete)


#################### WAVELET BASIS CONTRUCTION ########################

# 1. Generate a non-stationary auxiliary signal
set.seed(123)
length = 2^8
t <- seq(0, 1, length.out = length)
signal <- log(rho(t))
# signal <- -log(rho_star/(rho(t))-1)

# 2. Perform DWT with Daubechies wavelet (e.g. d8)
K <- log2(length)
refl = FALSE
wt <- dwt(signal, wf="haar", n.levels=K, boundary = ifelse(refl, "reflection", "periodic"))

# 3. Full set of Daubechies basis functions

basis_list <- list()

coarse <- paste0("s", K, sep = "")

# coarse basis functions
for(k in 1:length(wt[[coarse]])){
  tmp <- wt
  # zero all detail coefficients
  for(i in 1:K) tmp[[paste0("d",i)]] <- rep(0, length(tmp[[paste0("d",i)]]))
  # zero s6 then set one coefficient
  tmp[[coarse]] <- rep(0, length(tmp[[coarse]]))
  tmp[[coarse]][k] <- 1
  # reconstruct
  basis_list[[paste0("s",0, "_",k)]] <- idwt(tmp)
}

# detail basis functions
for(lvl in K:1){
  dname <- paste0("d", lvl)
  for(k in 1:length(wt[[dname]])){
    tmp <- wt
    # zero all coefficients
    for(i in 1:K) tmp[[paste0("d",i)]] <- rep(0, length(tmp[[paste0("d",i)]]))
    tmp[[coarse]] <- rep(0, length(tmp[[coarse]]))
    
    # set one coefficient
    tmp[[dname]][k] <- 1
    
    # reconstruct
    basis_list[[paste0("d",K-lvl,"_",k)]] <- idwt(tmp)
  }
}

name_vec <- names(basis_list)
levels <- as.integer(sub("^[A-Za-z](\\d+).*", "\\1", name_vec))

plot(t, basis_list$d8_16, type="l", main="Detail basis function level 6, index 60")

# Manual reconstruction using basis functions 
L = 6
manual_rec <- rep(0, length)

# Add coarse
for(k in 1:length(wt[[coarse]])){
  manual_rec <- manual_rec + wt[[coarse]][k] * basis_list[[paste0("s",0, "_",k)]]
}

# Add details
for(lvl in 0:(L-1)){
  dname <- paste0("d",lvl)
  for(k in 1:length(wt[[paste0("d",K-lvl)]])){
    manual_rec <- manual_rec + wt[[paste0("d",K-lvl)]][k] * basis_list[[paste0(dname,"_",k)]]
  }
}

#################### FREQUENTIST KERNEL ESTIMATE #####################
plot(rhohat(loc, covariate_process, method="ratio", n = length), 
     main = "Intensity estimates", legend = "none", ylim = c(0,1.3*max(rho(t))))
plot(t, rho(t), col = "black", type = "l")
lines(t, exp(manual_rec), col="purple", lty=4, lwd = 1)


L2_exp = matrix(NA,5,50)
L2_rel_exp = matrix(NA,5,50)
i = 1
discr <- seq(0,1, length.out = length)
for(n in c(1,2,4,8,16)){
  window <- owin(xrange = c(0,n), yrange = c(0,n))
  for(exp in 1:50){
    kernel <-rhohat(loc_list[[50*(i-1)+exp]], covariate_list[[50*(i-1)+exp]], method="ratio", n = length)
    L2_exp[i,exp]<-sum(abs(kernel$rho - rho(discr)))/length(discr)
    L2_rel_exp[i,exp]<- sum(abs(kernel$rho - rho(discr)))/(sum(rho(discr)))
    print(c(i, exp))
  }
  plot(kernel)
  i <- i+1
}

# Avarege L2 errros (and sd) as in Table 1 
funcs <- list(mean = mean, sd = sd)
result <- lapply(funcs, function(f) apply(L2_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,3), "(", round(result$sd,3), ")&"))

result <- lapply(funcs, function(f) apply(L2_rel_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,3), "(", round(result$sd,3), ")&"))

#################### BAYESIAN ANALYSIS ################################

setwd("~/Research/BezovLaplacePriors/CODE")
source(file = "wpCN.R")
folder = paste0("~/Research/BezovLaplacePriors/CODE/1dexp")
dir.create(folder)
setwd(folder)
discr <- seq(0,1, length.out = length) #seq(min(covariate_process[loc]), max(covariate_process[loc]), length.out = length)
n_iter <- 10000
# for(exp in 1:1){
exp = "exp_tent"
  setwd("~/Research/BezovLaplacePriors/CODE/1dexp")
  MCMC(exp, n_iter, Laplace = TRUE,
       loc, list(covariate_process),
       as.matrix(discr), window, 
       beta = 0.04, tau = 1, alpha = 1.5,
       shape = NA, rate = NA, "exponential", rho_star,
       basis_list, L, refl,
       adaptA = TRUE, b_a = 0.1,
       adaptT = TRUE, b_t = 0.1)
    
    name_vec <- names(basis_list)
    levels <- as.integer(sub("^[A-Za-z](\\d+).*", "\\1", name_vec))
    sum(levels<L)
  
    # rho_s = read.table("Post_r_star.csv", sep = ",", fill = TRUE, header=FALSE)
    # mean(rho_s[5000:n_iter,1])
    # plot(rho_s[,1], type = "l")
  
    post_alpha = read.table("Post_alpha.csv", sep = ",", fill = TRUE, header=FALSE)
    plot(post_alpha[,1], type = "l")
    
    tau_post = read.table("Post_tau.csv", sep = ",", fill = TRUE, header=FALSE)
    plot(tau_post[,1], type = "l")
  
    d <- 1
    basis_mat <- do.call(cbind, basis_list[1:sum(levels<L)])
    
    # upload posterior draws for rho
    # post_coeff = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
    # post_coeff <- apply(post_coeff, 2, as.numeric)
    # post_coeff <- apply(post_coeff[seq(5/10*n_iter,n_iter),], 2, function(x){dens <- density(x); dens$x[which.max(dens$y)]})
    # res_mat <- exp(post_coeff %*% t(basis_mat))
    # intensity <- res_mat
    # lines(discr, intensity, col = "blue", lwd=1)
    
    post_coeff = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
    post_coeff <- apply(post_coeff, 2, as.numeric)
    res_mat <- exp(post_coeff %*% t(basis_mat))
    intensity <- colMeans(res_mat[seq(5/10*n_iter,n_iter),], na.rm = TRUE)
    lines(discr, intensity, col = "blue", lwd=1)
    upper = apply(res_mat[seq(5/10*n_iter,n_iter),], 2, quantile, probs = 0.95, na.rm = TRUE)
    lower = apply(res_mat[seq(5/10*n_iter,n_iter),], 2, quantile, probs = 0.05, na.rm = TRUE)
    polygon(c(discr, rev(discr)), c(upper, rev(lower)), col = rgb(0, 1, 0, alpha = 0.2), border = NA)

    
    L2_bay_exp[i,exp]<- sqrt(sum((intensity - rho(discr))^2)/length(discr))
    L2_bay_rel_exp[i,exp]<- sqrt(sum((intensity - rho(discr))^2)/(sum(rho(discr)^2)))
  # } 

# Avarege L2 errros (and sd) as in Table 1 
funcs <- list(mean = mean, sd = sd)
result <- lapply(funcs, function(f) apply(L2_bay_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,3), "(", round(result$sd,3), ")&"))

result <- lapply(funcs, function(f) apply(L2_bay_rel_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,3), "(", round(result$sd,3), ")&"))

#################### GGPLOT 1D POSTERIOR #######################################

plot_list <-list()

which(lapply(loc_list, npoints)==446)
rug <- covariate_list[[209]][loc_list[[209]]]
kernel <- rhohat(loc_list[[209]], covariate_list[[209]], method="ratio", n = length)

plot_list[[3]] <- 
  ggplot(data.frame(x=discr, y=rho(discr)), aes(x = x, y = y)) +
  geom_line(linetype = "solid", color = "black", size = 1) +
  theme_minimal(base_family = "sans") +  # Clean white background
  theme(
    panel.grid.major = element_line(color = "gray80"),
    panel.grid.minor = element_line(color = "gray90"),
    text = element_text(color = "black")
  ) + labs(x = expression(z), y = expression(rho(z))) + 
  geom_line(data = data.frame(x=discr, y=kernel$rho), mapping = aes(x = x, y = y), 
            color = "firebrick", size = 1) + ylim(0,2500) + 
  geom_rug(data = data.frame(x = rug, y = 0), sides = "b") +
  geom_line(data = data.frame(x=discr, y=intensity), mapping = aes(x = x, y = y),
            color = "dodgerblue3", size = 1) +
  # geom_ribbon(data = data.frame(x = discr, y2 = upper, y1 = lower, y=intensity), mapping = aes(x = x, ymin = y1, y = intensity, ymax = y2),
  #             fill = "dodgerblue3", alpha = 0.2) + 
  geom_line(data = data.frame(x=t, y=intensity_g), mapping = aes(x = x, y = y),
            color = "seagreen4", size = 1) #+
  # geom_ribbon(data = data.frame(x = t, y2 = upper_g, y1 = lower_g, y=intensity_g), mapping = aes(x = x, ymin = y1, y = intensity_g, ymax = y2),
  #             fill = "seagreen4", alpha = 0.2)

plot_list[[1]]$layers <- c(geom_line(data.frame(x=t, y=rho(t)), mapping = aes(x = x, y = y), linetype = "solid", color = "black", size = 1),
                           plot_list[[1]]$layers)

combined_plot <- wrap_plots(plot_list, nrow = 1)
combined_plot


#################### DEFINITION OF 2-DIMENSIONAL COVARIATE PROCESS ###########################
# Larger length scale 
Cov2 <- exponential_cov(distance_matrix, length_scale = 1.5, sigma_2 = 1) + 1e-10 * diag(1,length(grid_points$x))
Chol2 <- Matrix::chol(Cov2)

covariate_process2 <- as.vector(rnorm(n = dim, mean = 0, sd = 1) %*% Chol2)
covariate_process2 <- pnorm((covariate_process2 - mean(covariate_process2))/sd(covariate_process2))
covariate_process2 <- im(matrix(covariate_process2, sqrt(dim), sqrt(dim))[sqrt(dim):1,],
                         xrange = window$xrange, yrange = window$yrange)
plot(covariate_process2)
#################### BIVARIATE INTENSITY FUNCTIONS #############################

# Choose among next 3 functions 

# isotropic double bump function
{
  rho1 <- function(z1, z2){
    100 * dmsn(cbind(z1, z2), xi=c(0.4, 0.6), Omega = diag(0.05, nrow = 2), alpha = c(3,-2), tau=1, dp=NULL, log=FALSE)
    }
  rho2 <- function(z1, z2){
    0 * dmsn(cbind(z1, z2), xi=c(0.3, 0.8), Omega = diag(0.03, nrow = 2), alpha = c(-1,-1), tau=0, dp=NULL, log=FALSE)
  }
  rho2d <- function(z1, z2){
    pmax(0, rho1(z1,z2) + rho2(z1,z2))
  }
  integrate2d(rho2d)
}
# monotonic slope function 
{
 rho1 <- function(z1, z2){
    6 * dmsn(cbind(z1, z2), xi=c(0.3, 0.3), Omega = diag(0.5, nrow = 2), alpha = c(-1, -1), tau=1, dp=NULL, log=FALSE)
  }
  rho2d <- function(z1, z2){
    100/0.465 * pmax(0, 2 - rho1(z1,z2))
  }
  integrate2d(rho2d)
}
# anisotropic minimum and maximum 
{
  rho2d <- function(x, y) {
    baseline <- 100
    
    # bump parameters (positive Gaussian)
    A_b <- baseline
    x_b <- 0.3; y_b <- 0.8
    sx_b <- 0.08; sy_b <- 0.50
    
    # hole parameters (negative Gaussian, deep enough to reach 0)
    A_h <- baseline   # ensures depth reaches zero
    x_h <- 0.8; y_h <- 0.3
    sx_h <- 0.08; sy_h <- 0.50   # parallel anisotropy (same orientation as bump)
    
    # helper: anisotropic Gaussian
    gauss2d <- function(x, y, A, x0, y0, sx, sy) {
      A * exp(-((x - x0)^2 / (2 * sx^2) + (y - y0)^2 / (2 * sy^2)))
    }
    
    bump <- gauss2d(x, y, A_b, x_b, y_b, sx_b, sy_b)
    hole <- gauss2d(x, y, A_h, x_h, y_h, sx_h, sy_h)
    
    f_raw <- baseline + bump - hole
    
    # clip at 0 (non-smooth floor)
    pmax(f_raw, 0)
  }
  integrate2d(rho2d)
}
# 2D spike 
{
K2d_sp <- function(u, v, p=4) {
  (1 + sqrt(u^2 + v^2))^(-p)
}

# spike centers (x_j, y_j)
x_j <- c(0.7)#c(0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.2, 0.6)
y_j <- c(0.8)#c(0.2, 0.4, 0.8, 0.6, 0.8, 0.1, 0.85, 0.35)
h_j <- c(15)#c(4, 5, 3, 6, 5, 8, 4, 6)        # heights
w_j <- c(0.1)#c(0.05, 0.08, 0.1, 0.07, 0.11, 0.09, 0.2, 0.1)  # widths

# define the function f(x,y)
rho2d <- Vectorize(function(x, y) {
  100/0.38 * sum(sapply(1:length(x_j), function(j) {
    h_j[j] * K2d_sp((x - x_j[j]) / w_j[j], (y - y_j[j]) / w_j[j])
  }))
})

# Example: evaluate on a grid
x <- seq(0,1,length=100)
y <- seq(0,1,length=100)
z <- outer(x,y, rho2d)
# Plot
image(x,y,z, col=terrain.colors(100))
contour(x,y,z, add=TRUE)

integrate2d(rho2d)
}
# 2D block 
{
  K2d <- function(t1, t2, s1, s2){
    (1 + sign(t1))/2 * (1 + sign(t2))/2 * (1 - sign(s1))/2 * (1 -sign(s2))/2
  }
  t1_j <- c(0.1)#c(0.1, 0.6)
  t2_j <- c(0.2)#c(0.2, 0.5)
  s1_j <- c(0.3)#c(0.3, 0.8)
  s2_j <- c(0.5)#c(0.5, 0.8)
  a_j  <- c(4)#c(4, -3)
  
  rho2d <- Vectorize(function(x, y) {
    100/3.06 * sum(sapply(1:length(h_j), function(j) {
      a_j[j] * (3.01 + K2d(x - t1_j[j], y - t2_j[j], x - s1_j[j], y - s2_j[j]))
    }))
  })
  integrate2d(rho2d)
}
#spike + block
{
  rho2d <- Vectorize(function(x, y) {
    100/0.42 * sum(sapply(1:length(x_j), function(j) {
      h_j[j] * K2d_sp((x - x_j[j]) / w_j[j], (y - y_j[j]) / w_j[j]) + 
        a_j[j] * (K2d(x - t1_j[j], y - t2_j[j], x - s1_j[j], y - s2_j[j]))
    }))
  })
}

# plot of true intensity
K = 6
exp_cov <- expand.grid(x = seq(0,1, length.out = 2**K), 
            y = seq(0,1, length.out = 2**K))
rho_imag <- im(matrix(rho2d(exp_cov$x,exp_cov$y),
                      sqrt(length(exp_cov$x)), sqrt(length(exp_cov$x)), byrow = TRUE),
               xrange = c(min(exp_cov$x),max(exp_cov$x)), yrange = c(min(exp_cov$y),max(exp_cov$y)))
plot(rho_imag, axes=TRUE, main = "Rho function", xlab = "First covariate", 
     ylab = "Second covariate")


#################### POINT PATTERN GENERATION #############################

loc2d <- rpoispp(lambda = im(matrix(rho2d(as.vector(covariate_process$v), 
                                          as.vector(covariate_process2$v)),
                                                50,50),
                                         xrange = window$xrange, yrange = window$yrange),
                                         win= window, nsim = 1)


#################### 2D WAVELET BASIS CONSTRUCTION #########################

refl=FALSE
#family = "DaubExPhase" and "DaubLeAsymm".
wd2d_obj <- imwd(rho_imag$v, filter.number=8, family="DaubExPhase", type="wavelet",
                 bc= ifelse(refl, "symmetric", "periodic"), RetFather=FALSE, verbose=FALSE)

recon_img <- imwr.imwd(wd2d_obj)

image(rho_imag, col=gray(0:255/255), main="Original")
image(im(recon_img), col=gray(0:255/255), main="Reconstructed")

d2_basis_list <- list()

coarse <- "w0Lconstant"

for(k in 1:length(wd2d_obj[[coarse]])){
  tmp <- wd2d_obj
  # zero all detail coefficients
  for(i in 0:(K-1)){
    D <- length(tmp[[paste0("w", i, "L1")]])
    tmp[[paste0("w", i, "L1")]] <- rep(0, D)
    tmp[[paste0("w", i, "L2")]] <- rep(0, D)
    tmp[[paste0("w", i, "L3")]] <- rep(0, D)
  } 
  # zero coarse then set one coefficient
  tmp[[coarse]] <- rep(0, D)
  tmp[[coarse]][k] <- 1
  # reconstruct
  d2_basis_list[[paste(coarse,k, sep = "_")]] <-  imwr.imwd(tmp)
}

for(lvl in 0:(K-1)){
  dname1 <- paste0("w", lvl, "L1")
  dname2 <- paste0("w", lvl, "L2")
  dname3 <- paste0("w", lvl, "L3")
  for(k in 1:length(wd2d_obj[[dname1]])){
    tmp <- wd2d_obj
    # zero all coefficients
    for(i in 0:(K-1)){
      D <- length(tmp[[paste0("w", i, "L3")]])
      tmp[[paste0("w", i, "L1")]] <- rep(0, D)
      tmp[[paste0("w", i, "L2")]] <- rep(0, D)
      tmp[[paste0("w", i, "L3")]] <- rep(0, D)
    } 
    
    tmp[[coarse]] <- rep(0, D)
    # browser()
    # set one coefficient
    tmp1 <- tmp
    tmp2 <- tmp
    tmp3 <- tmp
    
    tmp1[[dname1]][k] <- 1
    tmp2[[dname2]][k] <- 1
    tmp3[[dname3]][k] <- 1
    
    # reconstruct
    d2_basis_list[[paste0(dname1,"_",k)]] <- imwr.imwd(tmp1)
    d2_basis_list[[paste0(dname2,"_",k)]] <- imwr.imwd(tmp2)
    d2_basis_list[[paste0(dname3,"_",k)]] <- imwr.imwd(tmp3)
  }
}

#8. Manual reconstruction using basis functions 
L = 5
manual_rec <- matrix(0, 128, 128)

# Add coarse
for(k in 1:length(wd2d_obj[[coarse]])){
  manual_rec <- manual_rec + wd2d_obj[[coarse]][k] * d2_basis_list[[paste0(coarse, "_",k)]]
}

# Add details
for(lvl in 0:(L-1)){
  # browser()
  dname1 <- paste0("w", lvl, "L1")
  dname2 <- paste0("w", lvl, "L2")
  dname3 <- paste0("w", lvl, "L3")
  for(k in 1:length(wd2d_obj[[dname1]])){
    manual_rec <- manual_rec + wd2d_obj[[dname1]][k] * d2_basis_list[[paste0(dname1,"_",k)]]
    manual_rec <- manual_rec + wd2d_obj[[dname2]][k] * d2_basis_list[[paste0(dname2,"_",k)]]
    manual_rec <- manual_rec + wd2d_obj[[dname3]][k] * d2_basis_list[[paste0(dname3,"_",k)]]
  }
}

image(im(d2_basis_list$w5L3_100,
         xrange = c(min(exp_cov$x),max(exp_cov$x)), yrange = c(min(exp_cov$y),max(exp_cov$y)))
      , col=gray(0:255/255), main="Manual Reconstructed")

image(im(manual_rec,
      xrange = c(min(exp_cov$x),max(exp_cov$x)), yrange = c(min(exp_cov$y),max(exp_cov$y)))
      , col=gray(0:255/255), main="Manual Reconstructed")


#################### FREQUENTIS INFERENCE for INTENSITY FUNCTION ###########################

# average kernel 
kern2_est <- rho2hat(loc2d, covariate_process, covariate_process2, method = "ratio", dimyx = c(128,128), from = 0, to =1)
plot(kern2_est)
points(cbind(covariate_process[loc2d],covariate_process2[loc2d]), col = "green", pch = 16, cex = 0.2)
x <- as.vector(covariate_process$v)
y <- as.vector(covariate_process2$v)
points <- cbind(x,y)[complete.cases(cbind(x,y)),]
conv_hull <- chull(points)
conv_hull <- rev(c(conv_hull, conv_hull[1]))
poly_win <- owin(poly = list(x = points[,1][conv_hull], y = points[,2][conv_hull]))
lines(poly_win$bdry[[1]]$x, poly_win$bdry[[1]]$y, col = "white", cex = 2, pch = 16)

L2_exp = matrix(NA,5,50)
L2_rel_exp = matrix(NA,5,50)
i = 1
for(n in c(1,2,4,8,16)){
  window <- owin(xrange = c(0,n), yrange = c(0,n))
  for(exp in 1:50){
    kernel <-rho2hat(loc2d_list[[50*(i-1)+exp]], covariate_list1[[50*(i-1)+exp]], 
                     covariate_list2[[50*(i-1)+exp]], method="ratio", dimyx = c(64,64))
    L2_exp[i,exp]<- sqrt(sum((kernel$v - matrix(rho2d(exp_cov$x,exp_cov$y),
                                                sqrt(length(exp_cov$x)), sqrt(length(exp_cov$x)), byrow = TRUE))^2)/length(exp_cov$x))
    L2_rel_exp[i,exp]<- sqrt(sum((kernel$v - matrix(rho2d(exp_cov$x,exp_cov$y),
                                                    sqrt(length(exp_cov$x)), sqrt(length(exp_cov$x)), byrow = TRUE))^2)/(sum(rho2d(exp_cov$x,exp_cov$y)^2)))
    print(c(i, exp))
  }
  plot(kernel)
  i <- i+1
}

# Avarege L2 errros (and sd) as in Table 1 
funcs <- list(mean = mean, sd = sd)
result <- lapply(funcs, function(f) apply(L2_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,3), "(", round(result$sd,3), ")&"))

result <- lapply(funcs, function(f) apply(L2_rel_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,3), "(", round(result$sd,3), ")&"))


#################### BAYESIAN ANALYSIS ################################

L2_2dbay_exp = matrix(NA,5,10)
L2_2dbay_rel_exp = matrix(NA,5,10)


setwd("~/Research/BezovLaplacePriors/CODE")
source(file = "wpCN.R")
folder = paste0("~/Research/BezovLaplacePriors/CODE/2dexp")
dir.create(folder)
setwd(folder)
discr <- expand.grid(x = seq(0,1,length.out = 128), 
                     y = seq(0,1,length.out = 128))
n_iter <- 10000
# for(exp in 1:1){
exp = "spike_block_big_AD"
setwd("~/Research/BezovLaplacePriors/CODE/2dexp")
MCMC(exp, n_iter, Laplace = TRUE,
     loc2d, list(covariate_process, covariate_process2),
     as.matrix(discr), window, 
     beta = 0.04, tau = 20, alpha = 0.5,
     shape = NA, rate = NA, "exponential", 250,
     d2_basis_list, L, refl,
     adaptA = TRUE, b_a = 0.05,
     adaptT = TRUE, b_t = 0.1)

post_alpha = read.table("Post_alpha.csv", sep = ",", fill = TRUE, header=FALSE)
plot(post_alpha[c(1:n_iter),1], type = "l")

tau_post = read.table("Post_tau.csv", sep = ",", fill = TRUE, header=FALSE)
plot(tau_post[,1], type = "l")

name_vec <- names(d2_basis_list)
levels <- as.integer(sub("^[A-Za-z](\\d+).*", "\\1", name_vec))
d <- 2
basis_mat <- sapply(d2_basis_list[1:sum(levels<L)], function(M) as.vector(M))  


# upload posterior draws for rho
post_coeff = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
post_coeff <- apply(post_coeff, 2, as.numeric)
post_coeff <- apply(post_coeff[seq(5/10*n_iter,n_iter),], 2, function(x){dens <- density(x); dens$x[which.max(dens$y)]})
res_mat <- exp(post_coeff %*% t(basis_mat))
intensity <- res_mat

# post_coeff = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
# post_coeff <- apply(post_coeff, 2, as.numeric)
# res_mat <- exp(post_coeff %*% t(basis_mat))
# intensity <- colMeans(res_mat[seq(5/10*n_iter,n_iter),])

intensity_im <- as.im(matrix(intensity, nrow = sqrt(dim(discr)[1]), byrow = TRUE),
                      xrange = c(min(exp_cov$x),max(exp_cov$x)), yrange = c(min(exp_cov$y),max(exp_cov$y)))

# smooth_im <- Smooth(intensity_im,sigma = 0.01)

image(intensity_im, main="Posterior mean")

W <- Window(im_result2)
xr <- as.numeric(W$xrange)
yr <- as.numeric(W$yrange)
subW <- owin(
  xrange = c(mean(xr), xr[2]),
  yrange = c(mean(yr), yr[2])
)
subW <- owin(
  xrange = c(xr[1], mean(xr)),
  yrange = c(yr[1], mean(yr))
)
im_sub <- im_result2[subW, drop=FALSE]
im_smooth_sub <- Smooth(im_sub, sigma = 0.015)  # or any bandwidth you want
inside <- inside.owin(expand.grid(intensity_im$xcol, intensity_im$yrow)[,1],
                      expand.grid(intensity_im$xcol, intensity_im$yrow)[,2], w = subW)
im_result5 <- eval.im({
  ifelse(inside, im_smooth_sub, im_result2)
})
image(im_result5, main="Posterior mean")


points(cbind(covariate_process[loc2d],covariate_process2[loc2d]), col = "green", pch = 16, cex = 0.2)

# Avarege L2 errros (and sd) as in Table 2
funcs <- list(mean = mean, sd = sd)
result_rel <- lapply(funcs, function(f) apply(L2_2dbay_rel_exp, 1, f, na.rm = TRUE))
print(paste(round(result_rel$mean,2), "(", round(result_rel$sd,2), ")&"))
result <- lapply(funcs, function(f) apply(L2_2dbay_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,2), "(", round(result$sd,2), ")&"))
  

#################### Figure 3: functional estimates ################################ 
plot_list2 <- list()
i = 1
for(N in c(50, rho_star, 1000)){
  setwd("~/Reaserch/BezovLaplacePriors/CODE")
  folder = paste("your_folder_name/", N, sep = "")
  setwd(folder)
  exp = 1
  folder = paste("~/Research/BezovLaplacePriors/CODE/your_folder_name/", N, "/", exp, sep = "")
  setwd(folder)
  
  gs_m = read.table("Post_gp.csv", sep = ",", fill = TRUE, header=FALSE)
  gs_m <- apply(gs_m, 2, as.numeric)
  pp <- ppp(x = vertices[,1], y = vertices[,2],
            marks = colMeans(gs_m[seq(5/10 * (dim(gs_m)[1]), dim(gs_m)[1]),],na.rm = TRUE), window = owin(poly_win))
  post_mean_m <- Smooth(pp, kernel = "gaussian", dimyx = c(800, 800), method = "pwl")
  
  exp_cov <- expand.grid(x = seq(1.084202e-19, 1, length.out = 800), 
                         y = seq(1.084202e-19, 1, length.out = 800))
  
  img_df <- data.frame(value1 = as.vector(im_result4$v))
  img_df$value2 <- as.vector(im_result5$v)
  img_df$value3 <- as.vector(im_result6$v)
  img_df$x <- gridcentres(window, nx = 64, ny = 64)$y
  img_df$y <- gridcentres(window, nx = 64, ny = 64)$x
  
  plot_list2[[3]] <-
    ggplot() +
    geom_raster(data = img_df, aes(x = x, y = y, fill = value3)) +  
    scale_fill_gradientn(colors = c("darkblue", "mediumblue", "deeppink3", "deeppink3", "darkgoldenrod1"), 
                         name = expression(rho(z))) + # , limits = c(0, 55)
    coord_fixed() +  # Keeps aspect ratio correct
    theme_minimal() + 
    labs(x = expression(z[1]), y = expression(z[2])) + theme(legend.position = "none")
  
  i<-i+1
}

# add ground truth 
img_df <- data.frame(value = as.vector(rho_imag$v))
img_df$x <- gridcentres(window, nx = 64, ny = 64)$y
img_df$y <- gridcentres(window, nx = 64, ny = 64)$x

plot_list2[[4]] <- ggplot(img_df, aes(x = x, y = y, fill = value)) +
  geom_raster() +  
  scale_fill_gradientn(colors = c("darkblue","mediumblue", "deeppink3", "deeppink3", "darkgoldenrod1"),  
                       name = expression(rho(z))) + #, limits = c(0, 55)
  coord_fixed() +  # Keeps aspect ratio correct
  theme_minimal() + 
  labs(x = expression(z[1]), y = expression(z[2]))


combined_plot <- wrap_plots(plot_list2, nrow = 1)
combined_plot

