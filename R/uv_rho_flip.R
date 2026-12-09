# stored draws of dynamic paths are kept in the gauge rho >= 0: a negative-rho state is saved as its
# mirror (rho -> -rho, x_t -> (-1)^(t - 1) x_t), which has the same likelihood and path prior

# the paths of the mirror state, x_t -> (-1)^(t - 1) x_t (`X` actors x rank x N)
.lame_uv_mirror <- function(X) sweep(X, 3L, rep_len(c(1, -1), dim(X)[3L]), "*")
