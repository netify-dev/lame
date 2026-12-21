#' AME model fitting routine
#'
#' An MCMC routine providing a fit to an additive and multiplicative effects
#' (AME) regression model to cross-sectional relational data of various types.
#' This function supports both unipartite (square) and bipartite (rectangular)
#' networks. For longitudinal networks, use the \code{lame} function. The
#' additive and multiplicative effects framework is due to Hoff (2005, 2021).
#'
#' @details
#' This command provides posterior inference for parameters in AME models of
#' cross-sectional relational data under one of four families (normal, binary, ordinal, poisson).
#' The function supports both unipartite networks (square adjacency matrices) and
#' bipartite networks (rectangular adjacency matrices with distinct row and column
#' node sets) for single time point analysis.
#'
#' \strong{Model.} For a dyad \eqn{(i, j)} the AME linear predictor is
#'
#' \deqn{\eta_{ij} = \beta_0 + x_{ij}'\beta + a_i + b_j + u_i' D v_j,}
#'
#' where \eqn{\beta} are regression coefficients on dyadic / nodal
#' covariates, \eqn{a_i} is a row (sender) random effect, \eqn{b_j} is
#' a column (receiver) random effect, and \eqn{u_i' D v_j} is the
#' multiplicative latent-factor term (rank \code{R}). The observation
#' model is \eqn{Y_{ij} \sim F(\eta_{ij}, \theta)} with \eqn{F}
#' specified by \code{family} (Gaussian for \code{"normal"}, probit
#' for \code{"binary"}, etc.). For unipartite
#' (\code{symmetric = FALSE}) the residual error has dyad-level
#' correlation \eqn{\rho} between \eqn{(i, j)} and \eqn{(j, i)}; for
#' bipartite, dyad correlation is fixed at 0.
#'
#' \strong{Priors (in brief).} \eqn{\beta} has a Zellner-style g-prior
#' (\code{g}), with a flat prior on the intercept of a normal or count fit;
#' \eqn{(a_i, b_i)} are jointly Normal with covariance
#' \eqn{\Sigma_{ab}} (Inverse-Wishart prior \code{Sab0 / eta0});
#' \eqn{u_i, v_j} are independent Normal with covariance
#' \eqn{\Sigma_{uv}} (Inverse-Wishart prior with scale \code{kappa0 * Suv0}
#' and \code{kappa0} degrees of freedom);
#' the dyad-correlation \eqn{\rho} has a flat prior on \eqn{(-1, 1)} (the prior
#' \code{\link{lame}} uses), updated with Metropolis steps. See
#' \code{prior_summary(fit)} for the priors actually used.
#'
#' \strong{Binary fits.} A directed binary fit draws, every fifth sweep, each
#' actor's sender effect with its static row of U, then its receiver effect with
#' its static row of V, with the latent array integrated out given the shared
#' factor of each dyad, so that each cell contributes one probit factor: one
#' Metropolis-Hastings step per side from the Gaussian of the local quadratic
#' expansion of its conditional, then the latent array from its conditional. An
#' actor with few ties then crosses its posterior in a few sweeps. See
#' \code{\link{lame}}.
#'
#' \strong{Choosing R.} The multiplicative rank \code{R} controls the
#' dimensionality of latent homophily / heterogeneity not explained
#' by covariates and additive effects. \code{R = 0} fits an
#' additive-only social-relations model; \code{R = 1} or \code{2} is
#' typical for small / medium networks. A rank above \code{floor(n/3)} is
#' fitted like any other (on 18-actor panels with a rank-2 truth, ranks 6 to 17
#' ran without numerical failure; the chain mixed more slowly and the fitted
#' values lost accuracy gradually as the rank grew past the truth), so compare
#' ranks by their fit rather than by a cap. Latent factors capture
#' unobserved structure (clusters, hub patterns, transitive triangles
#' the covariates miss) and are accessed at \code{fit$U}, \code{fit$V}.
#'
#' \strong{Identifiability.} The latent factor term \eqn{u_i' D v_j}
#' is invariant to rotation and reflection of \eqn{U, V}; the package
#' canonicalises with an SVD so successive draws are interpretable.
#' For fits with both resolved actor margins enabled, one-mode and bipartite,
#' reporting centers static latent positions and transfers the removed row,
#' column and grand-mean components to the actor effects and intercept. A
#' symmetric shared actor absorbs half the grand constant in each margin when
#' no intercept is fitted. Restricted models retain sampled coordinates in
#' their stored factor draws. This reporting map
#' preserves each draw's predictor and leaves the sampler state unchanged.
#' For visual stability across posterior summaries see
#' \code{\link{procrustes_align}} and \code{\link{latent_positions}}.
#'
#' \strong{Theoretical Foundation:}
#'
#' The AME model decomposes network structure into several components:
#' \deqn{y_{ij} = \beta'x_{ij} + a_i + b_j + u_i'v_j + \epsilon_{ij}}
#' where:
#' \itemize{
#'   \item \eqn{\beta'x_{ij}}: Fixed effects of dyadic/nodal covariates
#'   \item \eqn{a_i}: Additive sender (row) effect for node i
#'   \item \eqn{b_j}: Additive receiver (column) effect for node j
#'   \item \eqn{u_i'v_j}: Multiplicative interaction between latent factors
#'   \item \eqn{\epsilon_{ij}}: Dyadic error term (may be correlated)
#' }
#'
#' This specification generalizes the social relations model (Warner et al. 1979)
#' and latent space models (Hoff et al. 2002) within a unified framework.
#'
#' \strong{Prior Distributions:}
#'
#' The model uses conjugate and semi-conjugate priors where possible:
#' \itemize{
#'   \item Regression coefficients: \eqn{\beta \sim N(0, g(X'X)^{-1})}, a g-prior that does not involve the
#'         residual variance (see \code{g} for its ridge and the intercept's extra variance). The intercept
#'         of a normal or count fit has a flat prior, so the level of the response moves the intercept and
#'         nothing else, and the slopes keep the prior they had beside it
#'   \item Additive effects: \eqn{(a_i, b_i)' \sim N(0, \Sigma_{ab})} jointly
#'   \item Covariance: \eqn{\Sigma_{ab} \sim IW(\eta_0, \eta_0 S_{ab0})} (inverse-Wishart)
#'   \item Multiplicative effects: \eqn{\Sigma_{uv} \sim IW(\kappa_0, \kappa_0 S_{uv0})} (\code{kappa0} and \code{Suv0} of \code{prior})
#'   \item Dyadic correlation: flat prior on \eqn{(-1, 1)} (the prior of
#'         \code{\link{lame}}), with Metropolis updates
#' }
#'
#' The inverse-Wishart prior on \eqn{\Sigma_{ab}} allows learning correlation between
#' sender and receiver effects, capturing reciprocity patterns.
#'
#' Note on the additive-effects variance scale: \code{Sab0} defaults to a
#' data-scaled matrix rather than a fixed \code{diag(2)}, in unipartite and
#' bipartite fits alike (one scale for both sides). For the \code{"normal"}
#' family the default is \code{Sab0 = diag(2) * vscale}, where \code{vscale} is an
#' empirical-Bayes moment estimate of the sender/receiver variance: the mean of
#' the variances of the centred row means and column means of \code{Y}. For
#' \code{"poisson"} the default prior, when no effects prior is supplied, has the
#' weight of one actor (\code{eta0 = 1}) and is centred at the effects covariance
#' (\code{va}, \code{cab}, \code{vb}; \code{va} and \code{vb} for a bipartite
#' fit, \code{va} for a symmetric one) that the fast route (\code{\link{ame_als}})
#' estimates for the same network, design and rank; where that fit fails or has
#' three or fewer actors observed as senders, or as receivers, and
#' when only \code{eta0} or \code{etaab} is supplied, the centre is the variance
#' of the centred log row and column rates. The \code{"binary"} and
#' \code{"ordinal"} families apply the same idea to a probit-moment residual.
#' One exception: a unipartite binary fit whose design has no column
#' (\code{intercept = FALSE} and no covariates) falls back to
#' \code{Sab0 = diag(2)} with \code{eta0 = 4}.
#' Call \code{prior_summary()} on a fitted object to see the prior actually used.
#'
#' The data scaling matters because the inverse-Wishart prior contributes
#' pseudo-data on the scale of \code{eta0 * Sab0} no matter what units \code{Y}
#' is in, so a fixed \code{Sab0 = diag(2)} pulls the additive-effects variances
#' \code{va}/\code{vb} upward whenever the true sender/receiver variance is well
#' below 1, most visibly at small \eqn{n}. The data-scaled default sets the
#' prior on the scale of \code{Y}; \code{prior_summary()} prints it.
#'
#' To use a fixed identity scale instead, pass
#' \code{prior = list(Sab0 = diag(2), eta0 = 4)}. Changing this prior can
#' affect other jointly estimated quantities as well as \code{va},
#' \code{vb} and \code{cab}. Matching these prior settings alone does not
#' establish equivalence to another package's posterior.
#'
#' \strong{Multiplicative Effects (Latent Factors):}
#'
#' When R > 0, the model includes R-dimensional latent factors:
#' \itemize{
#'   \item Asymmetric case: \eqn{u_i, v_j \in \mathbb{R}^R} with \eqn{u_i'v_j} interaction
#'   \item Symmetric case: \eqn{u_i = v_i} with eigendecomposition \eqn{ULU'}
#'   \item Captures homophily, transitivity, and community structure
#'   \item R chosen via model selection or set to 2-3 for visualization
#' }
#'
#' \strong{Estimation Algorithm:}
#'
#' The model uses a Gibbs sampler with the following updates:
#' 1. Sample latent Z given parameters (data augmentation for non-normal families)
#' 2. Update regression coefficients \eqn{\beta} via g-prior conjugate update
#' 3. Update additive effects (a,b) jointly with \eqn{\beta}
#' 4. Update covariance \eqn{\Sigma_{ab}} from inverse-Wishart
#' 5. Update multiplicative effects U,V via Gibbs or Metropolis-Hastings
#' 6. Update dyadic correlation \eqn{\rho} via Metropolis-Hastings
#' 7. Update variance \eqn{\sigma^2} (for continuous families)
#'
#' \strong{Standard Model Types:}
#'
#' The following data types/models are available:
#'
#' "normal": A normal AME model (identity link: \eqn{E[Y] = \eta}).
#'
#' "binary": A binary probit AME model (probit link: \eqn{P(Y=1) = \Phi(\eta)}).
#'
#' "ordinal": An ordinal probit AME model (cumulative probit link). An intercept
#' is not identifiable with data-induced cutpoints. Explicit cutpoints anchored
#' at zero carry an intercept by default.
#'
#' "poisson": An overdispersed Poisson-lognormal model for counts (negative
#' or non-integer observed values are an error):
#' \eqn{Y \sim \mathrm{Poisson}(e \exp(z))} with
#' \eqn{z \sim N(\eta, \sigma^2)}. Given \eqn{\eta} and \eqn{\sigma^2}, a
#' cell's mean count is \eqn{e \exp(\eta + \sigma^2/2)}. \code{YPM},
#' \code{fitted()} and \code{predict(type = "response")} report it at the
#' posterior mean \eqn{\eta} of the linear predictor and the posterior mean
#' \eqn{\sigma^2} of the residual variance, the form the fast estimators
#' report. Predictive quantiles and event probabilities come from posterior
#' predictive draws (\code{simulate()}, \code{predict(type = "distribution")}).
#' Zero exposure gives a structural zero count (cross-sectional fits use unit
#' exposure).
#'
#' @param Y For unipartite: an n x n square relational matrix. For bipartite:
#' an nA x nB rectangular relational matrix where nA is the number of row
#' nodes and nB is the number of column nodes. A cross-sectional
#' \pkg{netify} object is also accepted and converted with
#' \code{netify::to_lame()}; when \code{family} or \code{mode} is omitted,
#' the value inferred by \pkg{netify} is used. See family below for data
#' types; a logical matrix is read as 1 (\code{TRUE}) and 0, and fitted as binary when \code{family} is not given (a message says so; class \code{lame_logical_binary}). An actor with no observed cell (unipartite: none as sender and none
#' as receiver; bipartite: a row or a column with none), counting a cell left
#' unobserved by a missing covariate as unobserved, carries no information and
#' is left out of the fit before anything is sampled: a message names it and
#' \code{fit$dropped_actors} lists it.
#' An actor observed on one side only (unipartite: only as sender or only as
#' receiver) stays in the fit; the effect and position of its other side are
#' drawn from their distribution given the rest of the model, and a message
#' names it.
#' A network without row or column names is fitted in the order given, and
#' its actors are named \code{a01}, \code{a02}, ... (bipartite:
#' \code{row01}, ... and \code{col01}, ...), zero-padded to the width of the
#' count, as on every route; every output of the fit and \code{fit$dropped_actors}
#' carry those names, in that order. Unnamed \code{newdata} is read on the
#' actors of the data as given, in that order (see \code{\link{predict.ame}}).
#' @param Xdyad For unipartite: an n x n x pd array of dyadic covariates (e.g. distance, shared group). For
#' bipartite: an nA x nB x pd array. A 2-D matrix is read as a single dyadic covariate;
#' \code{Inf}/\code{NaN} entries are rejected. A one-mode network has no cell on its diagonal: what a
#' dyadic covariate holds there is not read. Coefficients are named after the slices
#' (\code{distance_dyad}); a slice with no name, or an empty or missing one, takes the name of its
#' place (\code{Xdyad2_dyad} for the second), as the columns of \code{Xrow} and \code{Xcol} do
#' (\code{Xrow1_row}, \code{Xcol1_col}).
#' @param Xrow For unipartite: an n x pr matrix of \strong{sender} (row) covariates (e.g. sender's age, group).
#' For bipartite: an nA x pr matrix of row-node covariates. A \code{data.frame} is accepted and coerced
#' to numeric matrix internally; one text column of distinct actor names (the id column of a node table read
#' from a file) is taken as its row names, and so is a first column of whole numbers that holds the
#' actor names of the network (country codes, say; a note says so), here and in \code{Xcol}. In a symmetric model (\code{symmetric = TRUE}) each node covariate enters a dyad through both of its actors.
#' @param Xcol For unipartite: an n x pc matrix of \strong{receiver} (column) covariates. For bipartite:
#' an nB x pc matrix of column-node covariates. A \code{data.frame} is accepted and coerced internally. In a symmetric model a node covariate may be given in \code{Xrow}, in \code{Xcol} or in both, and each distinct covariate enters once, as \code{<name>_node}.
#' @param rvar logical: fit row random effects (asymmetric case)? With one margin switched off, the coefficients are drawn with the other margin's effects integrated out, then those effects given them, as with both margins. The fast route (\code{method = "als"}) always fits the additive effects; a call that switches one off there is refused.
#' @param cvar logical: fit column random effects (asymmetric case)? See \code{rvar} for \code{method = "als"}.
#' @param dcor logical: fit a dyadic correlation (asymmetric case)? Note: not used for bipartite networks. With \code{method = "als"} the argument goes to \code{\link{ame_als}}, whose directed binary probit, Poisson or normal fit then has the correlation in its likelihood. In a directed binary fit with a static \eqn{\rho} every 25th sweep also draws \eqn{\rho} with the two latent responses of each dyad integrated out (bivariate normal probabilities of the observed pairs), then those responses given it, both exactly; given the latent responses alone \eqn{\rho} moves by about one over the square root of the number of dyads per sweep. A directed binary network with fewer than 2 percent ties gives a warning when fitted with \code{dcor = TRUE}: few dyads are then mutual, so \eqn{\rho} is informed mainly by the absence of mutual ties, and the warning says how to compare its posterior with the prior.
#' @param nvar logical: fit nodal random effects (symmetric case)? See \code{rvar} for \code{method = "als"}.
#' @param R integer: dimension of the multiplicative effects (can be zero). For bipartite networks,
#' this is used as the default for both R_row and R_col if they are not specified.
#' A binary fit whose multiplicative term reproduces the observed ties
#' exactly is separated: the size of the term is then set by its prior, the
#' fit says so, and the signs and the fitted probabilities are what the data
#' determine; a smaller \code{R} (down to zero for a panel whose ties barely
#' change over time) reproduces them without saturating.
#' @param R_row integer: for bipartite networks, dimension of row node multiplicative effects (defaults to R). When given, \code{R_row} and \code{R_col} decide the ranks and \code{R} fills only the one not given.
#' @param R_col integer: for bipartite networks, dimension of column node multiplicative effects (defaults to R, or to \code{R_row} when only that one is given, and likewise for \code{R_row}). The product \code{U G t(V)} has rank \code{min(R_row, R_col)}; a static fit with \code{method = "als"} estimates it at that rank and says so in a message of class \code{"lame_als_rank_pair"}. With only one of the two positive, a sampler fit drops the multiplicative term and says so in a message of class \code{"lame_rank_pair_dropped"}.
#' @param mode character: either "unipartite" (default) for square networks or "bipartite" for rectangular networks.
#' Not all combinations of \code{family} and \code{mode} are supported -- see the table under \strong{Supported
#' family x mode combinations} below.
#' A bipartite fit with static positions draws, every sweep and exactly, the split of scale and direction between the positions and the interaction matrix (\eqn{U A}, \eqn{A^{-1} G B^{-T}}, \eqn{V B}), which leaves every product unchanged.
#' @param family character: one of "normal","binary","ordinal","poisson"; not given, a
#' logical \code{Y} is fitted as "binary" and any other \code{Y} as "normal". See the
#' \strong{Supported family x mode combinations} table below for which combinations are valid; see \strong{Details}
#' for the model assumptions behind each family.
#' @param intercept logical: fit model with an intercept? An ordinal fit with data-induced
#' cutpoints has none, as its cutpoints take its place: \code{intercept = TRUE} leaves it out with a
#' warning. An ordinal fit with explicit cutpoints (anchored at zero) has one unless
#' \code{intercept = FALSE} is given.
#' With \code{intercept = TRUE}, a covariate constant over the observed cells (such as the first slice
#' of \code{YX_bin$X}) is the intercept's: it is dropped before fitting, the fit is the fit without it,
#' \code{fit$dropped_covariates} records it and \code{newdata} may still give it. A message (class
#' \code{lame_constant_covariate}) says so unless the covariate is named \code{intercept} and equals one. A set of covariates that spans the constant is
#' refused before fitting (class \code{lame_design_rank}) with the column to drop. With
#' \code{intercept = FALSE} a constant covariate is the intercept under its own name.
#' The intercept reported is the population intercept: the actor effects are not re-centred, so its
#' interval also carries the uncertainty about the mean effect of the actors. \code{\link{lame}}
#' reports the level of the observed actors (see its Details).
#' @param symmetric logical: Is the sociomatrix symmetric by design? A bipartite network is never symmetric, and \code{symmetric = TRUE} with \code{mode = "bipartite"} stops.
#' @param prior a list containing hyperparameters for the prior distributions.
#' Available options and their defaults:
#' \describe{
#'   \item{Sab0}{Prior scale matrix for the additive-effects covariance. A 2x2
#'         matrix where Sab0\\[1,1\\] is the prior variance for row effects,
#'         Sab0\\[2,2\\] is the prior variance for column effects, and off-diagonals
#'         control correlation between row and column effects. It defaults to
#'         \code{diag(2)} scaled to the observed sender/receiver heterogeneity
#'         in \code{Y}, in unipartite and bipartite fits alike (one scale for
#'         both sides; for \code{"poisson"}, the fast route's effects
#'         covariance), except a unipartite binary fit with no design column,
#'         which takes \code{diag(2)}. See the note on the
#'         additive-effects variance scale in Details. Pass \code{diag(2)}
#'         explicitly for a fixed unit-scale prior.}
#'   \item{eta0}{Prior degrees of freedom for the additive-effects covariance
#'         \eqn{\Sigma_{ab}} (default: 1 for a \code{"poisson"} fit given no
#'         effects prior, centred at the fast route's effects covariance (see
#'         Details); round(4 \\* vdfmlt) for a binary fit, where vdfmlt is a
#'         probit-moment variance multiplier estimated from \code{Y}, except 4
#'         for a unipartite binary fit with no design column; 4 for a unipartite
#'         ordinal fit; round(4 + 3 \\* n/100) otherwise (a normal fit, a
#'         bipartite ordinal fit), where n is the number of actors (of the larger
#'         mode in a bipartite fit, as in \code{\link{lame}})).
#'         Higher values impose stronger shrinkage of the row/column effects
#'         toward the prior scale. The multiplicative-effects degrees of
#'         freedom are controlled by \code{kappa0}, not \code{eta0}.}
#'   \item{etaab}{Prior degrees of freedom for covariance of additive effects
#'         (default: the value of \code{eta0}; when both are given, \code{etaab} is
#'         the one used). Controls shrinkage of row/column random effects.
#'         Larger values shrink effects toward zero.}
#'   \item{s20}{Fixed positive prior scale for the dyadic residual variance
#'         \eqn{v_e}. The prior has one degree of freedom. By default, normal
#'         fits use the variance of the observed responses, computed once before
#'         sampling; constant responses use their mean square, or 1 if all zero.
#'         Poisson fits use 1 on the latent log-rate scale. The resolved scale is
#'         reported as \code{fit$s2_prior_scale}. It is never recomputed from the
#'         current residuals. A supplied value overrides this default. In a
#'         bipartite cross-sectional \code{ame()} fit, \code{s20} also
#'         multiplies the coefficient prior variance (\code{g * s20}); its
#'         default there is the variance of the response for the normal family
#'         (so that the prior is the same in any unit of the response) and 1 on
#'         the latent scale of the other families, where a count fit can set it
#'         and a binary or ordinal fit, whose link fixes the scale, cannot (the
#'         entry is then one the model does not read, see below); elsewhere that
#'         prior is controlled separately by \code{g}.}
#'   \item{Suv0}{Inverse-Wishart (inverse) scale matrix for the
#'         multiplicative-effects covariance. The prior scale is
#'         \code{kappa0 * Suv0} and the prior mean is
#'         \code{kappa0 * Suv0 / (kappa0 - 2 * R - 1)}. When not supplied it
#'         is \code{s * diag(2 * R)}, \eqn{s} the scale of the additive effects
#'         estimated from the data, the one the default \code{Sab0} reads: for
#'         \code{"binary"}, the variance of the actor means of the
#'         standardised residuals \eqn{(y - \bar y) / \phi(\Phi^{-1}(\bar y))}
#'         of the less frequent value; for \code{"ordinal"}, the same probit
#'         moments of the ranks; for
#'         \code{"poisson"}, the variance of the centred log row and column
#'         rates; for \code{"normal"}, the square root of the mean variance of
#'         the row and column means of the centred response (in the unit of the
#'         response, as the product \eqn{u_i'v_j} is). Every period of a
#'         \code{\link{lame}} panel enters, and a single period gives the value of
#'         \code{ame()}.
#'         \code{\link{lame}} has the same default. A bipartite network and a symmetric one have no
#'         covariance of this kind, and the priors of their static positions are fixed. Bipartite,
#'         \eqn{U G V'}: the rows of \eqn{U} and of \eqn{V} are N(0, I) and the entries of the interaction
#'         matrix \eqn{G} are independent N(0, w), where w is the variance of the observed response in a
#'         normal fit and 1 in the other families. Symmetric, \eqn{U L U'}: each weight \eqn{L_r} is
#'         N(0, w) with the same w, and each column of \eqn{U} is N(0, I / \eqn{\tau_r}) with
#'         \eqn{\tau_r} Gamma(1, rate 1/2). Supplying \code{Suv0} or \code{kappa0} for either, or for
#'         \code{R = 0}, is an error of class \code{"lame_prior_unused"}.}
#'   \item{kappa0}{Prior degrees of freedom for the multiplicative-effects
#'         covariance \eqn{\Sigma_{uv}}. The default when R > 0 is
#'         \code{round((2 * R + 2) * m)}: \eqn{2R + 2}, the smallest value for
#'         which the prior has a finite mean, times
#'         \eqn{m = 0.25 / \overline{p(1 - p)}}, the inverse Bernoulli
#'         information of the cells relative to a cell at \eqn{p = 1/2}, with
#'         \eqn{p} the probit fit of
#'         the additive moments, for the \code{"binary"} family
#'         (\eqn{m \ge 1}), and \eqn{m = 1} for the
#'         others. A sparse network has little information per cell about its
#'         factors, and the prior then holds \eqn{\Sigma_{uv}} near the data
#'         scale \eqn{s I} with more pseudo-observations; \eqn{m} depends on
#'         the density, not on the number of actors. Higher values impose
#'         stronger shrinkage of the latent factors toward the prior scale.}
#'   \item{chain_extensions}{Number of times the chains are continued while the
#'   drift check or the between-chain check flags them (a drifting chain, an R-hat
#'   above its threshold, or a series with too few effective draws to compare the
#'   chains; default 3). Chains that still drift or disagree after the last
#'   extension are returned with a warning of class \code{lame_chain_unsettled}
#'   and \code{fit$auto_extend$settled = FALSE};
#'   chains still too short to compare are returned with a warning of class
#'   \code{lame_chain_not_compared} and \code{fit$auto_extend$settled = FALSE}; 0 decides on the first block. An extension is
#'   a block of \code{nscan} sweeps, longer when series are short of effective
#'   draws (see the convergence policy).}
#'   \item{uv_split_move}{Logical, default \code{TRUE}. For directed fits with latent factors
#'         (\code{R > 0}): draw the split of the scale between \eqn{U} and \eqn{V}
#'         exactly (\eqn{U \to cU}, \eqn{V \to V/c} leaves the product and the likelihood
#'         unchanged; with the covariance of the rows integrated out \eqn{\log c} has the
#'         matrix-t density along the orbit and is drawn by a slice step). The conditional
#'         draws moved the split by a few percent per sweep against a posterior sd of
#'         0.2 to 0.5. At \code{R >= 2} the rest of the gauge \eqn{U \to UA},
#'         \eqn{V \to VA^{-T}} is drawn the same way, one slice step for the scale of
#'         each column and one for each shear \eqn{A = I + h e_k e_l'}; for symmetric fits
#'         each column of \eqn{U} is split against its eigen-weight. For position paths
#'         (\code{dynamic_uv = TRUE}) \code{lame()} draws, under the same switch, the mirror
#'         of the persistence and the gauge of the paths from each period on (see
#'         \code{\link{lame}}).}
#'   \item{ordinal_scale_move}{Logical, default \code{TRUE}. For
#'         \code{"ordinal"} fits: each sweep also draws, exactly, the scale of the
#'         whole state (the coefficients, the additive effects and the latent
#'         array together, with the free cutpoints of
#'         \code{ordinal_cutpoints = "explicit"}) and, with the default
#'         data-induced cutpoints, the shift and the scale of the latent array
#'         alone, along transformations that keep every rank. The windows the ranks
#'         leave the latent values move the implied cutpoints by steps of
#'         \code{1 / number of cells}, while the scale of the configuration has
#'         a posterior of width \code{1 / sqrt(number of cells)} and the
#'         coefficients and the dyadic correlation follow it: on 150 actors a
#'         dyadic coefficient had 8 effective draws of 600 and the correlation 95,
#'         now 600 and 400. \code{FALSE} omits it; its work is recorded in
#'         \code{fit$ordinal_scale_move}. See \code{\link{lame}}.}
#'   \item{binary_scale_move}{Logical, default \code{TRUE}. For \code{"binary"}
#'         fits: every \code{binary_scale_every} sweeps the coefficients and the
#'         additive effects (and the interaction matrix of a bipartite fit with
#'         latent positions) are multiplied by a factor drawn exactly from its
#'         conditional density, with the latent array integrated out. The
#'         augmented sweep crosses that direction by steps of
#'         \code{1 / sqrt(number of cells)}, and when a covariate separates the
#'         ties the posterior along it is tens of times wider: on 30 actors,
#'         after 8,000 sweeps, the separating coefficient of a directed panel had
#'         12 effective draws of 2,000, now 460, and that of a bipartite panel,
#'         which had drifted over those sweeps (14.0 and 15.6 for two seeds),
#'         now has a posterior mean of 59 at 2,000, 8,000 and 32,000 sweeps. \code{FALSE} omits it; its
#'         work is recorded in \code{fit$binary_scale_move}. See
#'         \code{\link{lame}}.}
#'   \item{binary_scale_every}{Positive whole number, default 5: the sweeps
#'         between the draws of that factor.}
#' }
#' Common usage: prior = list(Sab0 = diag(c(2, 2)), eta0 = 10) for moderate
#' shrinkage, or prior = list(Sab0 = diag(c(0.5, 0.5))) for tighter control.
#' For a unipartite cross-sectional \code{ame()} fit the prior is controlled by
#' \code{Sab0}, \code{eta0}, \code{Suv0} and \code{g}.
#' An entry the model at hand does not read is an error of class \code{"lame_prior_unused"} that names it
#' (the effects prior of a fit without additive effects, \code{s20} of a binary or ordinal fit, asking
#' for a move the fit does not make; an entry set to \code{FALSE} switches a move off and is always taken).
#' With \code{method = "als"} a prior entry other than \code{s20} (normal and Poisson) is an error of class
#' \code{"lame_prior_unused"}: the fast route reads no other.
#' @param g optional positive \strong{scalar} regression prior scale, independent of
#' the residual variance. The unipartite Gaussian block uses precision
#' \code{(XtX + 1e-6 * diag(diag(XtX))) / g}, with \code{XtX} the cross product of the design over the
#' cells that hold an outcome (what a covariate holds behind a missing tie does not enter it); an all-ones first column
#' additionally receives intercept variance \code{100 * g / XtX[1,1]}. The intercept of a normal or count
#' fit has a flat prior instead, in both modes, and the slopes keep the marginal of the prior above: a
#' response measured from another zero gives the same fit with the intercept moved.
#' If not specified, \code{g = n_observed_cells * var(Y)} for normal data
#' and \code{g = n_observed_cells} otherwise, where observed cells exclude
#' the diagonal (before covariate-missingness propagation). Per-coefficient (vector) \code{g} is not supported by the
#' unipartite path. A bipartite fit has the prior \code{N(0, g s20)} on each
#' coefficient, with default \code{g = nA * nB} over the variance of the
#' covariate (over the cells that hold an outcome) for a slope, so the unit of a
#' covariate only rescales its coefficient (a \code{g} given in the call is per
#' unit of the covariate as given). Its zero only moves the intercept: in
#' both modes, and with \code{method = "als"}, the covariates enter measured from
#' their mean over the cells that hold an outcome in units of their standard
#' deviation there, and the coefficients are reported for the covariates as
#' given. A covariate in dollars, a year or a logged size far from zero gives the
#' fit of the standardised covariate with the slope per unit and the intercept
#' moved, in every family (the ranks of an ordinal response carry the level; a
#' model without a level keeps the zero and takes the root mean square as the
#' unit), the design is tested for collinearity in those units, and the prior of
#' the intercept of a binary fit applies to the level at the average
#' covariates. A finite positive \code{g} is required when regression
#' coefficients are fitted; invalid scales are not replaced or clipped.
#' The default is a unit-information prior on the scale of a unit-variance
#' Gaussian response. In a binary model a cell carries about a tenth of that
#' information, so the default acts like about ten cells. On sparse or weak data
#' it stabilises the coefficients and holds separated ones finite; when the
#' signal is very strong it pulls slopes toward zero by about ten cells over the
#' number of observed cells, 1 to 2 percent on networks of 500 to 1,000 cells.
#' A larger \code{g} weakens the prior. In a unipartite fit \code{ame()} leaves
#' the intercept nearly flat, while \code{lame()} gives it the same unit
#' information, so the two can differ on a covariate collinear with the intercept.
#' \emph{Note:} \code{g} is a top-level argument to \code{ame()},
#' \strong{not} an element of \code{prior = list(...)}; passing
#' \code{prior = list(g = 0.1)} is refused, as any name \code{prior} does
#' not read is (class \code{lame_prior_unknown}).
#' @param seed random seed for the MCMC sampler (default 6886). The sampler
#'   is seeded internally with this value, so the same call gives the same
#'   draws in any session that uses the same random number generators
#'   (\code{RNGkind()}; R's defaults unless changed), and an external
#'   \code{set.seed()} call has \emph{no} effect on the chain -- pass a
#'   different \code{seed} here to vary the draws (e.g. when running multiple
#'   chains). The caller's \code{.Random.seed} is restored on exit, so fitting
#'   never perturbs your RNG stream.
#'   \code{seed = NULL} draws one seed from the session's random numbers (so a
#'   \code{set.seed()} before the call governs it, and the stream moves on by that
#'   one draw); the fit uses it and records it in its call, so \code{update()}
#'   reruns the same chain.
#' @param nscan number of iterations of the Markov chain (beyond burn-in)
#' @param burn burn in for the Markov chain. Typical use is \code{burn} far
#' smaller than \code{nscan}; \code{burn > nscan} is allowed but warns.
#' @param odens output density (thinning interval) for the Markov chain.
#' \code{nscan / odens} samples are stored. Each stored iteration also draws a
#' posterior predictive replicate (for \code{YPM} and the goodness-of-fit
#' statistics) from the chain's random numbers, so runs with one seed and
#' different \code{odens} are different chains of the same posterior.
#' @param plot logical: plot the fit (\code{\link{plot.ame}}) when the run
#'   ends? Default \code{FALSE}.
#' @param verbose logical: print progress while running? Default TRUE.
#' @param gof logical: calculate goodness of fit statistics? Setting to TRUE
#'   adds approximately 2-5% to runtime. For faster sampling without GOF overhead,
#'   set gof=FALSE and use gof() after model fitting.
#' @param custom_gof optional function or list of named functions for computing
#'   custom goodness-of-fit statistics. Each function must accept a single matrix Y
#'   as input and return a numeric vector. If a single function is provided, it
#'   should return a named vector. If a list of functions is provided, each function
#'   should return a single value and will be named according to the list names.
#'   Custom statistics will be computed in addition to default statistics.
#'   Each function is called once on the observed network before any draw; an
#'   error there, or a value that is not numbers, stops the fit. On a draw, an
#'   error or a value that is not as many numbers as on the observed network
#'   leaves the draw's entries \code{NA}, and the fit warns once with their
#'   count. Random numbers a function draws come from a stream of its own, so
#'   the fit is the same whatever the function draws.
#'   Example: custom_gof = function(Y) c(density = mean(Y > 0, na.rm = TRUE))
#' @param start_vals List from previous model run containing parameter starting values for new MCMC.
#'   Every slot holds finite numbers (\code{Z} may hold \code{NA} for cells started as in a cold
#'   start); other values are refused. The start values of a \code{lame()} fit, which hold one value
#'   per period, start the network at their means over the periods.
#' @param periodic_save logical: save the results so far to \code{out_file} during the run, at the fractions \code{save_interval} of the stored draws.
#' @param out_file path of the file for the periodic save (with \code{periodic_save = TRUE}), an R data file read with \code{load()}; for example \code{out_file = "~/Desktop/ameFit.rda"}. It holds one object, \code{fit}: a list with the draws stored so far (\code{BETA}, \code{VC}), the posterior means so far (\code{APM}, \code{BPM}), \code{GOF}, the data and \code{start_vals}, the state of the chain at the save, from which a later call continues (\code{start_vals = fit$start_vals}). With several chains (the default) each chain writes its own file, named with \code{_chain1}, \code{_chain2}, ... before the extension. A directory that does not exist is created. Refused before sampling (class \code{lame_bad_argument}): a path that names a directory, a file whose directory cannot be created or written to, and a file that is there and may not be written to. Each save is written whole (to a temporary file beside the file, then renamed over it); a file that is there keeps its permissions, and a symbolic link is followed to the file it names. A save that fails later in the run warns once and the run goes on.
#' @param save_interval quantile interval indicating when to save during the post-burn-in period, a number in (0, 1].
#' @param model.name optional string for model selection output
#' @param posterior_opts optional list of posterior draw-storage options,
#'   usually built with \code{\link{posterior_options}}. Recognised names
#'   (unknown names trigger a warning): \code{save_UV}, \code{save_UV_draws},
#'   \code{save_ab}, \code{thin_UV}, \code{thin_ab}.
#'   \code{save_UV = TRUE} stores per-iteration latent-position draws on
#'   \code{fit$U_samples} / \code{fit$V_samples} (\code{[actor, dim, draw]}
#'   arrays; bipartite fits also store the interaction-matrix draws on
#'   \code{fit$G_samples}); \code{save_UV_draws} (the \code{\link{lame}}
#'   spelling) is accepted as an alias. \code{save_ab = TRUE} stores
#'   additive-effect draws on \code{fit$a_samples} / \code{fit$b_samples}
#'   (a symmetric fit has one effect per actor: the two hold the same draws).
#'   \code{thin_UV} / \code{thin_ab} thin the stored draws. Default
#'   \code{NULL}.
#' @param cores integer or \code{NULL}: workers for the chains. The chains run
#'   forked on Unix, at most one worker per chain; \code{NULL} uses
#'   \code{getOption("lame.cores")} if set and otherwise all cores but one.
#'   A forked chain whose R session ends (killed, say) stops at its next check
#'   of the time, within a second, and exits.
#'   Windows runs the chains one after the other. A chain samples on up to 4
#'   threads once its network has 10000 cells (its share of the free cores while
#'   chains run at once, at most \code{OMP_NUM_THREADS} when that is a positive
#'   whole number and no option is set); \code{options(lame.cores = k)} caps chains and threads
#'   together at \code{k}, and while \code{R CMD check} runs (2 cores) or
#'   \code{OMP_THREAD_LIMIT} is a positive whole number the package stays within
#'   that limit. Inside a forked process (\code{parallel::mclapply()}) the chains
#'   run one after the other on one thread.
#' @param chains integer: the number of independently seeded chains (default 2,
#'   or \code{getOption("lame.chains")}). Chain \eqn{k} runs with seed
#'   \code{seed + 1000 * (k - 1)}. With \code{chains > 1} the chains are checked,
#'   compared and pooled (see the convergence policy); \code{chains = 1} runs one
#'   chain and the drift check only.
#' @param use_sparse_matrices logical: use sparse matrix storage for large networks? (default: FALSE).
#'   Recommended only for truly sparse networks (< 10% non-zero entries).
#' @param method character: \code{"mcmc"} (default, the Bayesian MCMC fit) or
#'   \code{"als"} (the fast, MCMC-free empirical-Bayes fit, which reports a
#'   standard error for every estimate). When \code{method = "als"}, the settings of the sampler (\code{nscan},
#'   \code{burn}, \code{odens}, \code{start_vals}, ...) are named in a message of class
#'   \code{"lame_als_ignored_args"} and not used, and an argument that asks for a model the fast fit does
#'   not fit (\code{g}, \code{rvar = FALSE}, \code{intercept = FALSE}, ...) is refused with class
#'   \code{"lame_als_model_argument"}; the call forwards to \code{\link{ame_als}}, which uses \code{prior$s20}.
#'   With \code{method = "als"}, a binary network whose observed density \eqn{d} has
#'   \eqn{\min(d, 1 - d) < 0.20} (ties among the observed cells, the diagonal of a one-mode network left out,
#'   pooled over periods) is fitted with a warning: there the sampler is the better choice.
#' @param bootstrap integer (for \code{method = "als"}; a bootstrap, its settings or
#'   \code{multistart} asked of the sampler is an error of class \code{"lame_unused_argument"}): number of
#'   bootstrap replicates. \code{0} (default) skips the bootstrap: the fit
#'   already carries analytic standard errors. \code{N >= 40} runs \code{N}
#'   replicates and attaches the result so that \code{vcov()},
#'   \code{\link{confint}} and \code{summary()} report bootstrap errors for the
#'   coefficients, with the analytic error kept where the bootstrap gives none
#'   (a smaller positive \code{N} is an error); see \code{bootstrap} in
#'   \code{\link{ame_als}}.
#' @param bootstrap_type character (only used when \code{method = "als"}):
#'   \code{"parametric"} (default) or \code{"block"}; a single network runs the
#'   parametric scheme.
#' @param bootstrap_block_length integer: block length for the block bootstrap.
#' @param bootstrap_seed optional integer seed for the bootstrap; \code{NULL}
#'   (the default) uses \code{seed}, so the same call gives the same bootstrap.
#'   The seed used is kept in \code{fit$meta$bootstrap_seed}.
#' @param multistart character (only used when \code{method = "als"} and
#'   \code{R > 0}): \code{"none"} (default), \code{"cheap"} (4 starts), or
#'   \code{"full"} (8 starts). Forwarded to \code{\link{ame_als}}, which
#'   reruns the block-coordinate fit from several starts and keeps the one
#'   with the lowest objective.
#' @param ... not used; any argument is refused (class \code{lame_unused_argument}).
#'   A \code{lame()}-only argument (e.g. \code{dynamic_beta},
#'   \code{period_exposure}) is refused with a pointer to \code{\link{lame}}.
#' @param save_log_lik logical: attach a per-iteration matrix of matched
#'   observed marginal scores. LOO and WAIC additionally require a verified
#'   observed likelihood factorization; directed residual dyad correlation
#'   prevents cellwise factorization. Default \code{FALSE}.
#' @param log_lik_method \code{"observed_exact"} (default) supports normal,
#'   binary, Poisson-lognormal and explicit-cutpoint ordinal marginal scores.
#'   Poisson scores are integrals over the latent count scale, computed for
#'   all cells of a draw at once: Gauss-Hermite rules at each cell's mode,
#'   and for cells those leave open trapezoid rules between cuts whose
#'   omitted tails concavity bounds; two rules must agree to 1e-10 or better.
#'   Data-induced ordinal models are refused.
#'   \code{"observed_approx"} retains the existing approximate diagnostic
#'   scores for them without claiming an observed likelihood.
#'   AME does not save latent Z draws for augmented scoring. Inspect
#'   \code{fit$log_lik_contract}; approximate diagnostics cannot be used
#'   for observed-data LOO or WAIC.
#' @param ordinal_cutpoints character: cutpoint convention for
#'   \code{family = "ordinal"}. \code{"data_induced"} (default) uses the
#'   data-induced cutpoints; \code{"explicit"} samples ordered cutpoints with the first fixed at zero and unit latent residual
#'   variance, the free cutpoints under a flat prior on their ordered values. Independent directed and symmetric models use the Cowles (1996)
#'   marginal Metropolis-Hastings update. Directed models with \code{dcor = TRUE}
#'   use cutpoint Gibbs updates conditional on the correlated latent observations,
#'   each followed by a joint move of the cutpoint with the latent values of the
#'   two categories it bounds. A message reports a category with fewer than five
#'   observations, whose cutpoint the data identify only weakly.
#'   Under data-induced cutpoints a constant covariate has no level to explain,
#'   as the cutpoints take the place of an intercept: it is left out of the fit
#'   with a message that names it (class \code{lame_ordinal_constant_covariate});
#'   a symmetric fit leaves out a constant dyadic covariate the same way and
#'   refuses a constant nodal one (it pairs its row and column covariates by
#'   position), with the same class.
#'   Explicit cutpoints are supported for unipartite models; predictions retain
#'   the original numeric category labels and use each saved cutpoint draw.
#'   Ignored for other families.
#'
#' @section Supported family x mode combinations:
#' Every \code{family} is supported under
#' both \code{mode}s.
#'
#' \tabular{lll}{
#'   \strong{family}  \tab \strong{unipartite} \tab \strong{bipartite} \cr
#'   normal           \tab yes                 \tab yes                \cr
#'   binary           \tab yes                 \tab yes                \cr
#'   ordinal          \tab yes                 \tab yes                \cr
#'   poisson          \tab yes                 \tab yes                \cr
#' }
#'
#' Symmetric (\code{symmetric = TRUE}) fits require a symmetric \code{Y} and
#' symmetric \code{Xdyad} slices: the regression term of a symmetric fit is
#' symmetric, so an asymmetric slice is an error (class
#' \code{lame_symmetric_xdyad}) that names the slice. Replace it by
#' \code{(X + t(X)) / 2}. A value missing in one triangle of a slice is not an
#' asymmetry: it is filled from the other triangle (see \emph{Missing
#' covariates}). \code{\link{lame}} applies the same checks to every period,
#' and the ALS routes (\code{method = "als"}, \code{\link{ame_als}}) refuse an
#' asymmetric slice the same way.
#' \code{family = "ordinal"} with \code{symmetric = TRUE} is supported via the
#' unit-variance unordered-dyad samplers for either cutpoint convention,
#' which mirror upper-triangle draws to the lower
#' triangle so \eqn{Z = t(Z)} holds at every sweep.
#'
#' \strong{Symmetric input given as one triangle.} When
#' \code{symmetric = TRUE}, a dyad observed in one cell only (the upper or
#' lower triangle stored alone, or holes in either) takes that value in both
#' cells, so one triangle gives the same fit as the full matrix. A dyad whose
#' two observed cells differ is refused (class \code{lame_not_symmetric}).
#' \code{lame()} and the fast routes apply the same rule to every period.
#'
#' @section Data preparation:
#' \code{ame()} accepts a matrix directly. For long-format edgelists,
#' bipartite data, and covariates, use \pkg{netify} to build the network object
#' and pass that object as \code{Y}. \code{ame()} will call
#' \code{netify::to_lame()} internally. If you already have an \pkg{igraph} or
#' \pkg{network} object and only need a plain adjacency matrix,
#' \code{\link{as_lame_y}} is still available as a small convenience helper.
#'
#' Directed normal MCMC models with estimated reciprocity use a flat prior
#' on the full open interval \eqn{(-1,1)}. If every observed reciprocal
#' response pair is exactly equal, the posterior can be improper at
#' \eqn{\rho = 1}. A conservative structural check counts reciprocal pairs and
#' bounds the antisymmetric actor/regression design dimension. With
#' multiplicative rank \code{R}, it also includes a conservative \code{n * R}
#' factor bound. The check refuses cases where the pair count exceeds that
#' combined bound by two or more (the posterior is improper from that excess
#' under this prior); it does not certify propriety of other
#' designs. For an undirected network,
#' use \code{symmetric = TRUE}; to fix reciprocity at zero in a directed
#' model, use \code{dcor = FALSE}. An exactly symmetric \code{Y} fitted with
#' \code{symmetric = FALSE} has equal reciprocal cells. A binary, ordinal or
#' count model fits it, and so does a normal model with \code{dcor = FALSE}
#' (the two cells of a dyad then count as two observations); the posterior of
#' the dyadic correlation concentrates near one, and a message says so and
#' points at \code{symmetric = TRUE}, which fits the undirected model. A
#' normal model with \code{dcor = TRUE} goes through the check above: beyond
#' its bound the fit is refused with the same pointer, and within it the
#' model is fitted with the message.
#'
#' For an undirected/symmetric network, pass \code{symmetric = TRUE}; for a
#' rectangular two-mode network (students x courses, donors x candidates), pass
#' \code{mode = "bipartite"} or build the \pkg{netify} object with
#' \code{mode = "bipartite"}. \code{Xrow} and \code{Xcol} accept either a
#' numeric matrix or a data.frame (coerced internally); \code{Xdyad} must be a
#' 3-D array \code{n x n x p} of numeric covariates with no
#' \code{Inf}/\code{NaN}.
#'
#' @section Missing covariates:
#' A cell whose dyadic covariate, sender (row) covariate or receiver (column)
#' covariate is missing is an unobserved tie, for unipartite and bipartite
#' networks alike: it is set to \code{NA} in \code{Y} before the design is
#' built, the sampler augments it like any other missing cell, and the
#' covariate coefficients are estimated from the complete cells. A message
#' gives the number of such cells. A missing value is never modelled as 0,
#' which would bias the coefficient of a covariate that is not centred: the
#' fitted value of such a tie is computed at the covariate's average over the
#' observed ties. In an
#' undirected network (\code{symmetric = TRUE}) a dyad has one covariate value:
#' a hole in one triangle of a dyadic covariate is filled from the other
#' triangle (a message gives the number of values), so the slice stays
#' symmetric and the dyad stays observed, and a dyad missing in both triangles
#' is unobserved. A missing node covariate removes the actor's row and column.
#' A covariate that is missing everywhere stops the fit. \code{\link{lame}}
#' (per period) and the ALS routes (\code{\link{ame_als}}) apply the same rule
#' and give the same messages. Where the network is missing and the covariate
#' is not, the covariate's value is what the sampler imputes and predicts the
#' tie from: a code for a missing value there (say -99) is to be given as
#' \code{NA}. Far from the covariate's other values it holds the coefficient's
#' chain in place, and the fit says so (a warning of class
#' \code{lame_unobserved_leverage}).
#'
#' @section Collinear covariates:
#' A regression design whose columns are aliased over the observed
#' cells (a covariate that duplicates another, or one that is a linear
#' combination of others, counting the intercept and the sender and receiver
#' covariates) is an error of class \code{lame_design_rank}. It names the
#' aliased columns and the combination each equals: the data cannot separate
#' their coefficients, so the posterior along that direction would be the
#' prior's alone. A covariate constant over the observed cells is dropped instead
#' (see \code{intercept}). A column is aliased when it is a combination of the columns
#' before it to a relative 1.5e-7, the collinearity below which the cross products
#' the coefficient updates work with keep fewer than two digits; a design that is
#' only nearly collinear is fitted.
#'
#' @section When to use AME vs ERGM:
#' AME and ERGM are complementary tools for binary network analysis,
#' not direct substitutes. \strong{ERGM} is a class of exponential-family
#' models built around explicit network statistics (counts of edges,
#' mutual ties, triangles, geometrically-weighted shared partners, ...).
#' You write the statistics you think matter, ERGM gives you their
#' coefficients. ERGM excels when you have a substantive theory about
#' which configurations drive tie formation.
#'
#' \strong{AME} models latent homophily / heterogeneity directly via
#' sender, receiver, and multiplicative latent-factor effects. You don't
#' enumerate triadic terms; the multiplicative-effects rank \code{R}
#' captures higher-order structure (clustering, transitivity, hub
#' patterns) implicitly. AME excels when (a) you have dyadic / nodal
#' covariates whose effects you want to interpret cleanly without ERGM
#' degeneracy, (b) higher-order structure is "nuisance" that you want
#' to absorb but not parameterise, or (c) you need a posterior
#' distribution over predictions for forecasting or imputation.
#'
#' Practical guidance: if your research question is "do nodes that
#' share attribute X tend to form triangles together?", reach for
#' ERGM's \code{gwesp}. If your research question is "controlling for
#' unobserved sender / receiver heterogeneity and latent clustering,
#' what is the effect of dyadic covariate X?", reach for AME. The
#' \code{R = 0} additive-only case is the social relations model
#' (Warner, Kenny, Stoto 1979); \code{R >= 1} adds latent space.
#'
#' @section ERGM to AME translation:
#' For users coming from \code{statnet::ergm}, the rough analogues are:
#' \tabular{ll}{
#'   \strong{ERGM term}            \tab \strong{AME analogue} \cr
#'   \code{edges}                  \tab \code{intercept} (probit link, not logit) \cr
#'   \code{nodecov("x")}           \tab \code{Xrow = x} or \code{Xcol = x} \cr
#'   \code{nodematch("g")}         \tab dyadic covariate via \code{\link{nodematch}(g)} into \code{Xdyad} \cr
#'   \code{nodefactor("g")}        \tab dyadic covariate via \code{\link{nodefactor}(g)} into \code{Xdyad} (drop one level) \cr
#'   \code{absdiff("z")}           \tab dyadic covariate via \code{\link{absdiff}(z)} into \code{Xdyad} \cr
#'   \code{mutual}                 \tab \code{dcor = TRUE} -> the \code{rho} parameter (probit-scale, not log-odds; not numerically comparable to ERGM's \code{mutual}) \cr
#'   \code{gwesp} / transitivity   \tab \code{R >= 1} multiplicative latent factors (not the same statistic) \cr
#'   sender activity heterogeneity \tab \code{rvar = TRUE}, gives \code{a_i}, \code{va} \cr
#'   receiver popularity heterog.  \tab \code{cvar = TRUE}, gives \code{b_j}, \code{vb} \cr
#' }
#' For \code{family = "binary"} the link is probit, so the intercept is on the
#' probit scale; do not compare it to an ERGM \code{edges} estimate by simple
#' arithmetic.
#'
#' @section Migration from amen:
#' Both \code{amen} and \code{lame} export \code{ame()}; loading both
#' packages fires a startup warning telling you to call
#' \code{lame::ame(...)} or \code{amen::ame(...)} explicitly.
#'
#' For default cross-sectional calls, \code{lame::ame()} follows the
#' \code{amen::ame()} interface: the \code{fit$BETA} slot is a
#' 2-D \code{[n_stored, p]} matrix in both packages, so scripts that
#' call \code{colMeans(fit$BETA)} or \code{apply(fit$BETA, 2, mean)}
#' continue to work unchanged. \code{lame} additionally accepts
#' \code{family = "binary"} (which \code{amen} 1.4.5 no longer
#' accepts; \code{amen} requires \code{"bin"}). Progress output is
#' controlled by \code{verbose}, which takes the place of the \code{print}
#' argument of \code{amen::ame()}; a call that passes \code{print = ...}
#' warns that the argument is unrecognised.
#'
#' The cross-sectional path has no \code{dynamic_beta} option (an
#' AR(1) prior on a single-period coefficient is unidentified), so the
#' \code{BETA} 3-D shape that \code{lame()} can produce never arises
#' from \code{ame()}. See \code{\link{lame}} for the longitudinal path
#' and the silent-aggregation hazard with 2-D \code{apply(fit$BETA, 2, mean)}
#' scripts under \code{dynamic_beta = TRUE}.
#'
#' @section Notes on priors:
#' \itemize{
#'   \item The regression-coefficient prior is a Zellner g-prior
#'         (\code{beta ~ N(0, g * (XtX)^-1)} where \code{XtX} is
#'         the design cross-product; it does not involve the residual
#'         variance, see \code{g}). \code{g} is a \emph{top-level}
#'         argument of \code{ame()}, not an entry in \code{prior = list(...)}
#'         (a common slip). The intercept of a normal or count fit is left
#'         out of it (a flat prior): a response measured from another zero
#'         gives the same fit with the intercept moved.
#'   \item There is no per-coefficient prior knob. If you need student_t,
#'         horseshoe, or to centre a slope away from zero, AME does not
#'         currently expose it; the g-prior structure is the only knob.
#'   \item An unknown name in \code{prior = list(...)} is an error of class
#'         \code{"lame_prior_unknown"} (a typo like \code{Sab = ...} instead of
#'         \code{Sab0} would otherwise be dropped without a word).
#'   \item The priors weigh more the less a network holds. The intervals were
#'         checked on simulated networks with a known truth (100 or 200 a
#'         design). In binary networks of 30 to 50 actors with ties on about a
#'         third of the dyads the 95 percent intervals held every coefficient
#'         and variance component in 0.90 to 0.98 of the networks. In sparse
#'         ones (ties on a tenth to a sixth of the dyads) the random parts are
#'         less determined and their priors draw them towards zero: the
#'         covariance of the sender and receiver effects was held in 0.79 to
#'         0.94 and their variances in 0.81 to 0.99, and at rank 2 with 40
#'         actors the dyadic coefficient in 0.87, read low by under one
#'         posterior standard deviation (chains six times longer gave the
#'         same). At rank 0 and 1 the coefficient was held in 0.91 to 0.99,
#'         and at rank 2 with 80 actors every interval in 0.92 to 0.96.
#' }
#'
#' @section Chains and convergence policy:
#' \code{ame()} runs \code{chains} chains (default 2; \code{options(lame.chains = k)}
#' sets another default). Chain \eqn{k} is seeded with \code{seed + 1000 * (k - 1)},
#' so \code{chains = 1} is the first chain of a two-chain fit. On Unix the chains
#' run forked, on at most \code{cores} workers (all cores but one by default); on
#' Windows they run one after the other. The draws do not depend on the number of
#' workers. The result is the pooled fit of \code{\link{combine_ame_chains}}, with
#' \code{fit$chains}, \code{fit$chain_seeds}, \code{fit$rhat} (the R-hat of each
#' monitored series with its effective draws per split chain, pooled \code{ess} and
#' of the least-mixing chain \code{ess_chain}, its \code{threshold}, whether the
#' chains hold enough effective draws to be compared on it, \code{informative}, and
#' how many that takes, \code{ess_needed}; \code{ess} and \code{ess_chain} count effective
#' draws per split chain, half of one chain, while the \code{ESS} column of \code{summary()} is
#' the total over all chains), the state each chain stopped in, and the \code{chain_indicator}
#' that \code{as_draws()} and \code{trace_plot()} use. Two chains cost twice the CPU
#' time and about the same wall time on a multicore machine.
#'
#' At the end of the post-burn run every chain is checked, and the chains are
#' compared with each other. Within a chain, the first and last thirds of the
#' stored draws of the intercept (or first coefficient), \code{va}, \code{vb},
#' \code{ve} and \code{rho} are compared with batch-means standard errors (ten
#' batches per third); a quantity is flagged when the two means differ by more than
#' half a posterior standard deviation of the whole series and by more standard
#' errors than the drift threshold. Between chains, the split rank-normalised R-hat
#' (Vehtari et al., 2021) of each series of the monitored set is compared with its
#' threshold, the larger of 1.05 and the value settled chains of the same length and
#' autocorrelation stay under. Both thresholds are set so that chance alone flags
#' settled chains anywhere in the fit with probability about 1 percent per check.
#' The chains are compared on a series only when they hold enough effective draws
#' (about 35 to 40 per split chain) for its threshold to catch chains one posterior
#' standard deviation apart at least 95 percent of the time; a series with fewer is
#' flagged as having too few effective draws to compare (see \emph{Gate thresholds}
#' in \code{\link{lame}}). The monitored set is every regression coefficient,
#' \code{va}, \code{vb}, \code{cab}, \code{ve}, \code{rho}, the free cutpoints of an explicit
#' ordinal fit (\code{fit$ALPHA}), and summaries of the
#' additive and latent structure recorded at every stored draw (the rms of
#' \code{a} and \code{b}, the largest actor effect, the rms of the latent product
#' \eqn{UV'}, the norm of \code{G} of a bipartite fit and the split of scale between
#' \code{U} and \code{V} of a directed fit). The dyadic products are not
#' monitored. Quantities a fit reports as not estimated are left out, and a run
#' with fewer than 60 stored draws per chain is not checked (\code{print()} says
#' so). The gate is computed on the draws the returned fit holds (the last block of
#' every chain), and \code{summary()} and \code{\link{compute_mcmc_diagnostics}}
#' report the same statistic of the same draws: the Rhat and Threshold columns of
#' \code{summary()} are \code{fit$rhat} for every monitored coefficient and
#' variance component.
#'
#' When a chain drifts, an R-hat exceeds its threshold or a series has too few
#' effective draws to compare, every chain is extended by a block of sweeps from its
#' own final state (the seeds advance by the sweeps already run); the flagged block
#' counts as extra burn-in, its draws are discarded, and both checks run again. The
#' block is \code{nscan} sweeps or, when series are short of effective draws, long
#' enough for each to hold a quarter more than it needs at its autocorrelation (at
#' most four times \code{nscan}; the stored draws grow with the block). Up to
#' \code{prior$chain_extensions} extensions are made (default 3). The returned fit
#' holds the draws of the last block, and \code{fit$auto_extend} records the
#' extensions, the sweeps discarded, the length of the last block
#' (\code{block_nscan}) and the quantities that triggered each. If a chain of the
#' last block still drifts or an R-hat is still above its threshold (or
#' \code{prior$chain_extensions} is 0), \code{ame()} returns the fit with its draws and
#' a warning of class \code{lame_chain_unsettled} that names the quantities still
#' moving; \code{fit$auto_extend$settled} is \code{FALSE}, \code{fit$auto_extend$moving}
#' lists them, \code{fit$rhat} holds the monitored table (R-hat, effective draws,
#' threshold and verdict of every series), \code{print()} and \code{summary()} say
#' that the chain had not settled, and \code{lame_resume(fit, nscan = nscan)} continues
#' every chain. Inspect the traces or run longer before relying on such a fit. If the chains of the last
#' block only hold too few effective draws on some series, the fit is returned with
#' a warning of class \code{lame_chain_not_compared} that names them and the
#' \code{nscan} that would be enough, and \code{fit$rhat} marks them
#' \code{informative = FALSE}; that fit, like one whose run stopped at
#' \code{max_seconds}, has \code{fit$auto_extend$settled} \code{FALSE}, \code{print()}
#' says so with a call that continues every chain as printed:
#' \code{lame_resume(fit, nscan_more = K, max_seconds = Inf)}, \code{K} the
#' sweeps the stopped chains had left, or \code{lame_resume(fit, nscan_more = K)},
#' \code{K} one more block, when the chains were not compared. \code{prior = list(chain_extensions = 0)} decides on
#' the first block; \code{chains = 1} runs one chain with the drift check only. No
#' chain that still drifts, or an R-hat still above its threshold, after the last
#' extension is returned with its draws. The
#' measured rates are in \code{\link{lame}}.
#'
#' @return
#' A list of class \code{"ame"} with the entries below. With \code{method = "als"}
#' the value is the object of \code{\link{ame_als}} (class \code{"ame_als"}),
#' described on that page: it holds estimates and standard errors in place of
#' draws, and its \code{YPM} and \code{fitted} are lists with one matrix per
#' period. \code{fitted()}, \code{predict()}, \code{coef()}, \code{confint()}
#' and \code{summary()} read a fit of either route. Every fit carries
#' \code{fit$record}, the one record of the model as fitted, its data, its chains
#' and its files that \code{\link{combine_ame_chains}} and \code{update()} go by;
#' \code{\link{lame}} describes it.
#'
#' \strong{Posterior Samples (full MCMC chains):}
#' \item{BETA}{Regression coefficients (\code{nscan/odens} x p matrix; one
#' row per stored draw). A fit of positive rank with both margins fitted (\code{rvar}
#' and \code{cvar}; \code{nvar} of a symmetric fit) is reported with the positions centred
#' over the actors: the row, column and overall means taken out of the product go to the
#' additive effects and the intercept (to the additive effects alone without an
#' intercept), and every fitted value is unchanged}
#' \item{VC}{Variance components (\code{nscan/odens} x k matrix)}
#' \item{dropped_actors}{present when actors with no observed cell were left
#' out of the fit (see \code{Y}): their names, a character vector, or for
#' \code{mode = "bipartite"} a list with the row actors in \code{row} and the
#' column actors in \code{col}. Every other element is the fit of the
#' remaining actors.}
#' \item{GOF}{Goodness-of-fit statistics ((\code{nscan/odens} + 1) x 5 matrix;
#' three columns, \code{sd.rowmean}, \code{sd.colmean} and \code{four.cycles},
#' for \code{mode = "bipartite"}).
#' First row contains observed values, remaining rows contain posterior predictive samples.
#' See \code{\link{gof}} for post-hoc computation and \code{\link{gof_plot}} for visualization.}
#'
#' \strong{Posterior Means (averaged over chain):}
#' \item{APM}{Additive row/sender effects (n-vector)}
#' \item{APM_sd, BPM_sd}{posterior standard deviation of each additive effect
#'   (static effects), used by \code{simulate()} to draw the effects}
#' \item{BPM}{Additive column/receiver effects (m-vector); NULL for symmetric networks}
#' \item{U}{Multiplicative row/sender factors (n xR matrix): the factors of the
#' posterior mean product \code{UVPM} (plus the mean of \code{UV_MEAN} when the fit has
#' one) at rank R, columns in decreasing order of its singular values (see
#' \code{\link{latent_positions}})}
#' \item{V}{Multiplicative column/receiver factors (m xR matrix); NULL for symmetric networks}
#' \item{L}{Eigenvalue matrix (R xR diagonal); symmetric networks only}
#' \item{G}{Bipartite networks only: the interaction matrix of \eqn{U G V'},
#' the identity, so that \eqn{U G V'} is the best rank-R part of \code{UVPM} (plus the
#' mean of \code{UV_MEAN} when the fit has one)}
#' \item{UV_MEAN}{For a fit with an intercept and a positive rank that has a margin
#' switched off (\code{rvar} or \code{cvar}, or \code{nvar} of a symmetric fit), other
#' than an ordinal fit with data-induced cutpoints, a draws x 1 matrix: the average of
#' \eqn{U G V'} (\eqn{G} the identity on a one-mode fit) over the cells, which the data
#' identify only together with the intercept. The reported intercept of each draw carries
#' it, \code{UVPM} has it removed, and \code{U}, \code{V} factor \code{UVPM} plus its
#' mean}
#' \item{U_sd, V_sd}{With saved latent draws (\code{posterior_options(save_UV =
#' TRUE)}), the posterior standard deviation of each coordinate of \code{U} and
#' \code{V}, each draw matched onto the reported positions by a move that
#' leaves its product unchanged}
#' \item{YPM}{Stored response-scale fitted value: the average over the stored
#' draws of the mean response given each draw, which is the tie probability for
#' binary fits, the linear predictor for normal fits and the expected category
#' value for ordinal fits with explicit cutpoints. For data-induced ordinal
#' fits it is the average of ten outcomes replicated at
#' each stored draw. For Poisson fits it is the mean count
#' \eqn{\exp(\eta + \sigma^2 / 2)} at the posterior means of the linear
#' predictor and of the residual variance; see the Poisson model details.}
#'
#' \strong{Metadata:}
#' \item{family}{Model family (normal, binary, etc.)}
#' \item{mode}{Network mode (unipartite or bipartite)}
#' \item{sampler_health}{For MCMC fits, counts of numerical failures,
#' separated from valid prior-bound rejections. A numerical failure in a
#' sampler step aborts the fit with an error of class
#' \code{lame_sampler_failure} that carries the counts in its \code{health}
#' field, so a returned fit has none. A proposal outside the prior's box
#' (\code{prior$uv_max_abs}, \code{prior$G_max}) is a Metropolis rejection of
#' the model: that conditional keeps its state, and the rejections are counted
#' here. U and V proposal counts in bipartite fits are per proposed actor row
#' and G counts per Gaussian interaction-matrix draw.}
#' \item{sampler_health_iterations}{Number of burn-in plus production sweeps
#' included in the MCMC health counts. U and V proposal counts in bipartite
#' fits can exceed this number because each sweep visits multiple actor rows.}
#' \item{ordinal_scale_move}{For \code{"ordinal"} fits, the sweeps the scale moves
#' visited (\code{visits}) and the sweeps at which the scale of the whole state
#' moved (\code{orbit_moved}); absent when the moves did not run}
#' \item{binary_scale_move}{For \code{"binary"} fits, the draws of the scale of the linear
#' predictor (\code{visits}), the evaluations of its density they used (\code{evals}) and the
#' draws that moved the state (\code{moved}); absent when the draw did not run}
#' \item{symmetric}{Logical indicating if network is symmetric}
#' \item{R}{Dimension of multiplicative effects}
#' \item{prior_supplied}{\code{TRUE} when \code{prior} carried \code{Sab0},
#'   \code{eta0} or \code{etaab}}
#'
#' \strong{Optional Posterior Samples (if requested via posterior_options):}
#' \item{U_samples}{Samples of U (n x R x iterations array). The draws of all chains share one orientation, the first
#'   chain's; the orientation itself is a convention, as only products such as U V' are identified}
#' \item{V_samples}{Samples of V (m x R x iterations array)}
#' \item{a_samples}{Samples of row effects (n x iterations matrix)}
#' \item{b_samples}{Samples of column effects (m x iterations matrix); in a
#'   symmetric fit the same draws as \code{a_samples}}
#'
#' \strong{Note on the latent-scale matrices:}
#' The posterior-mean multiplicative product is stored on the fit
#' (\code{UVPM}, or \code{ULUPM} for symmetric fits); EZ (the expected
#' latent network) is not stored, to save memory. \code{reconstruct_EZ(fit)} returns the linear
#' predictor (link scale, not response scale).
#'
#' \strong{Generating posterior distributions:}
#' Use \code{posterior_options()} during model fitting to save full posterior samples;
#' \code{confint()}, \code{tidy()}, \code{as_draws()}, \code{latent_positions()} and
#' \code{simulate()} summarise them.
#' \item{model.name}{Name of the model (if provided)}
#' @seealso \code{\link{lame}} for longitudinal models,
#'   \code{\link{gof}} for post-hoc goodness-of-fit computation,
#'   \code{\link{gof_plot}} for visualizing GOF results,
#'   \code{\link{latent_positions}} for extracting latent positions as a tidy data frame,
#'   \code{\link{procrustes_align}} for Procrustes alignment of latent positions,
#'   \code{\link{summary.ame}} for model summaries,
#'   \code{\link{coef.ame}} for coefficient extraction
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#' @examples
#' \donttest{
#' data(YX_nrm)
#' # the default runs two chains and compares them on the regression
#' # coefficients, variance components and effect summaries; 120 stored draws
#' # per chain hold enough effective draws to compare them
#' fit <- ame(YX_nrm$Y, Xdyad = YX_nrm$X, burn = 100, nscan = 1200, odens = 10,
#'            verbose = FALSE)
#' summary(fit)
#' fit$rhat  # between-chain split R-hat, threshold and verdict of every series
#' # the defaults (burn = 500, nscan = 10000, odens = 25) are the length of a final run
#' }
#'
#' @export ame
ame <- function(
	Y,
	Xdyad = NULL,
	Xrow = NULL,
	Xcol = NULL,
	rvar = TRUE,
	cvar = TRUE,
	dcor = !symmetric,
	nvar = TRUE,
	R = 0,
	R_row = NULL,
	R_col = NULL,
	mode = c("unipartite", "bipartite"),
	family = "normal",
	intercept = !(family %in% c("ordinal", "ord")),
	symmetric = FALSE,
	prior = list(),
	g = NA,
	seed = 6886,
	nscan = 10000,
	burn = 500,
	odens = 25,
	verbose = TRUE,
	gof = TRUE,
	custom_gof = NULL,
	plot = FALSE,
	start_vals = NULL,
	periodic_save = FALSE,
	out_file = NULL,
	save_interval = 0.25,
	posterior_opts = NULL,
	cores = NULL,
	chains = .lame_chains_default(),
	use_sparse_matrices = FALSE,
	method = c("mcmc", "als"),
	bootstrap = 0L,
	bootstrap_type = c("parametric", "block"),
	bootstrap_block_length = 1L,
	bootstrap_seed = NULL,
	multistart = c("none", "cheap", "full"),
	save_log_lik = FALSE,
	ordinal_cutpoints = c("data_induced", "explicit"),
	...,
	# after `...` so a typo such as `model = "bin"` cannot partial-match into it
	log_lik_method = c("observed_exact", "observed_approx"),
	model.name = NULL
) {
	.lame_full_paths("out_file")
	# the arguments as given, for update() and lame_resume() (.lame_given_args)
	.lame_call_values <- .lame_given_args(environment())
	# a fingerprint of the data arguments, so that update() and lame_resume() can tell whether the
	# names in the saved call still hold the data this fit is built on
	# the data arguments are forced once, here, so that an argument that fails to evaluate stops
	# with its own error and is never forced a second time
	if (!missing(Y)) force(Y)
	force(Xdyad); force(Xrow); force(Xcol)
	# one check per argument the caller gave (R/check_args.R)
	.chk_fit_args()
	# one network: a panel (an actors by actors by periods array) is fitted by lame()
	if (!missing(Y) && is.array(Y) && length(dim(Y)) != 2L) {
		.chk_fail("Y", "one network (a matrix) for {.fn ame}", Y, environment(), extra = c("i" = "A panel of networks is fitted with {.fn lame}."))
	}
	.core_save_targets_check(method, periodic_save, out_file, chains = chains)
	.lame_input_print <- .lame_input_fingerprint(if (!missing(Y)) Y, Xdyad, Xrow, Xcol)
	# a logical network (TRUE / FALSE ties) is read as 1 / 0, and as binary when family is not given
	# the expression given as Xdyad, read before Xdyad is named, for the covariate's name
	.xdyad_expr <- substitute(Xdyad)
	# the network as the fits read it (.core_entry_network)
	.family_logical <- FALSE
	if (!missing(Y)) {
		.entry <- .core_entry_network(Y, Xdyad, Xrow, Xcol, family, missing(family), mode, panel = FALSE, start_vals = start_vals)
		Y <- .entry$Y; Xdyad <- .entry$Xdyad; Xrow <- .entry$Xrow; Xcol <- .entry$Xcol
		if (.entry$logical) { family <- "binary"; .family_logical <- TRUE }
		rm(.entry)
	}
	.core_netify_input(
		environment(),
		Y,
		Xdyad,
		Xrow,
		Xcol,
		mode,
		family,
		missing(mode),
		missing(family),
		symmetric,
		missing(symmetric),
		longitudinal = FALSE,
		caller = "ame",
		method = method
	)

	# resolve ordinal_cutpoints early so the non-ordinal warning fires once
	log_lik_method <- .chk_choice(log_lik_method)
	ordinal_cutpoints <- .core_ordinal_cutpoints_family(.chk_choice(ordinal_cutpoints), family)

	# lame()-only arguments have no meaning on a single cross-section
	.ame_refuse_lame_args(names(list(...)))
	# any other name is an argument ame() does not take: refused, as lame() refuses it
	.lame_refuse_dots(list(...), "ame")

	# ALS fits go to the fast estimator
	method <- .chk_choice(method)
	if (identical(method, "als")) {
		.mc_als <- match.call()
		.mode_als <- .chk_choice(mode)
		return(.ame_als_route(
			.mc_als,
			.mode_als,
			.chk_choice(multistart),
			Y,
			Xdyad,
			Xrow,
			Xcol,
			R,
			R_row,
			R_col,
			family,
			intercept,
			symmetric,
			rvar,
			cvar,
			nvar,
			g,
			bootstrap,
			bootstrap_type,
			bootstrap_block_length,
			bootstrap_seed,
			verbose,
			seed,
			dcor,
			prior,
			.xdyad_expr,
			.family_logical,
			.lame_input_print,
			.lame_call_values
		))
	}

	intercept <- if (missing(intercept)) .lame_ordinal_default_intercept(intercept, family, ordinal_cutpoints) else
		.lame_ordinal_intercept(intercept, family, ordinal_cutpoints)
	# match call and mode
	mc <- .lame_call_head(match.call(), "ame")
	if (.family_logical) mc$family <- "binary"
	mode <- .chk_choice(mode)
	# the sampler does not do the work of the fast route (a bootstrap, several starts), and a one-mode
	# network has one rank
	.core_mcmc_refuse_fast_requests(bootstrap, bootstrap_type, bootstrap_block_length, bootstrap_seed, multistart)
	if (identical(mode, "unipartite")) .core_refuse_two_mode_ranks(R_row, R_col)

	# a chain of a multi-chain fit is a call with chains = 1 and a marker on the
	# prior; a call with chains > 1 runs the chains and pools them
	.ame_prior_carried <- .core_prior_carried(prior)
	if (.ame_prior_carried) attr(prior, "lame_prior_carried") <- NULL
	.blk <- attr(prior, "lame_chain_block", exact = TRUE)
	if (!is.null(.blk)) {
		attr(prior, "lame_chain_block") <- NULL
		mc <- .blk$mc
		# the fingerprint of the data the user gave (.lame_with_input_print)
		.lame_input_print <- .ame_core_env$input_print %||% .lame_input_print
		# one copy of the arguments per fit, on the pooled fit, none per chain
		.lame_call_values <- NULL
	} else {
		chains <- .lame_chains_check(chains)
		if (chains > 1L) {
			# a 2-d dyadic covariate takes its slice name here, as a single chain names it
			if (is.matrix(Xdyad)) Xdyad <- .ae_name_dyad_slice(Xdyad, .ae_dyad_expr_name(.xdyad_expr) %||% .lame_default_cov_names(1L, "dyad"))
			return(.lame_chains_from_ame(environment(), mc, chains))
		}
	}

	po <- .ame_posterior_opts(posterior_opts, R, R_row, R_col, save_log_lik)
	posterior_opts <- po$posterior_opts
	want_log_lik <- po$want_log_lik
	rm(po)
	# dynamic_beta is available in lame() only

	# restore the global RNG stream on exit
	.local_seed(NULL)

	# valid families, with the short amen spellings as aliases
	family <- .core_family_alias(family)
	.lame_explicit_ordinal_support(
		family,
		ordinal_cutpoints,
		identical(mode, "bipartite"),
		symmetric,
		dcor
	)
	.lame_validate_score_request(family, ordinal_cutpoints, log_lik_method, want_log_lik)
	# validate Y and the key MCMC arguments up front
	chk <- .ame_check_network(Y, Xdyad, Xrow, Xcol, family, mode, symmetric, dcor, intercept, rvar, cvar, R, R_row, R_col,
		g, prior, nscan, burn, odens)
	Y <- chk$Y
	dcor <- chk$dcor
	.rho_no_pairs <- chk$rho_no_pairs
	rm(chk)
	# covariate finiteness and shape checks; covariates aligned to Y by actor name
	cov <- .ame_check_covariates(Y, Xdyad, Xrow, Xcol, .xdyad_expr)
	Xdyad <- cov$Xdyad
	Xrow <- cov$Xrow
	Xcol <- cov$Xcol
	rm(cov)
	dr <- .ame_drop_empty(Y, Xdyad, Xrow, Xcol, mode, symmetric, intercept, R, R_row, R_col)
	Y <- dr$Y
	Xdyad <- dr$Xdyad
	Xrow <- dr$Xrow
	Xcol <- dr$Xcol
	dropped_actors <- dr$dropped_actors
	constant_covariates <- dr$constant_covariates
	rm(dr)
	# the entries of `prior` that ame() reads
	known_prior <- c(
		"Sab0", "eta0", "etaab", "Suv0", "kappa0",
		"s20",
		"uv_split_move", "ordinal_scale_move", "binary_scale_move", "binary_scale_every", "chain_extensions"
	)
	.ab_prior_supplied <- .ame_check_prior(prior, known_prior, family, mode, symmetric, R, rvar, cvar, nvar,
		.ame_prior_carried, periodic_save, out_file)

	# default effects prior of a count sampler from the fast route's effects covariance
	# (.ame_pois_effects_prior), computed once for all chains of a multi-chain call
	if (identical(family, "poisson") && !.ab_prior_supplied) {
		prior <- .lame_startup_value(
			"pois_prior",
			list(prior, Y, Xdyad, Xrow, Xcol, R, mode[1L], symmetric),
			function() .ame_pois_effects_prior(
				prior,
				Y,
				Xdyad,
				Xrow,
				Xcol,
				R,
				mode[1L],
				symmetric,
				longitudinal = FALSE
			)
		)
	}
	# the start-up values of a multi-chain call are all computed by now
	.lame_startup_done()

	# unipartite dispatch
	if (mode == "unipartite") {
		if (nrow(Y) != ncol(Y)) {
			.lame_abort(c(
				"Matrix Y must be square for unipartite networks.",
				"i" = "Y has dimensions {nrow(Y)} x {ncol(Y)}.",
				"i" = "Use mode='bipartite' for rectangular matrices."
			))
		}
		# symmetric ordinal uses one unit-variance utility per unordered dyad, mirrored each sweep

		# a warning of failed custom statistics is kept with the fit that raised it and said for the fit
		# that is returned, which an automatic extension replaces (.custom_gof_keep_warning)
		fit <- .custom_gof_keep_warning(ame_unipartite(
			Y = Y,
			Xdyad = Xdyad,
			Xrow = Xrow,
			Xcol = Xcol,
			rvar = rvar,
			cvar = cvar,
			dcor = dcor,
			nvar = nvar,
			R = R,
			family = family,
			intercept = intercept,
			symmetric = symmetric,
			prior = prior,
			g = g,
			seed = seed,
			nscan = nscan,
			burn = burn,
			odens = odens,
			verbose = verbose,
			gof = gof,
			custom_gof = custom_gof,
			start_vals = start_vals,
			periodic_save = periodic_save,
			out_file = out_file,
			save_interval = save_interval,
			model.name = model.name,
			posterior_opts = posterior_opts,
			use_sparse_matrices = use_sparse_matrices,
			ordinal_cutpoints = ordinal_cutpoints
		))
		if (!isTRUE(.blk$nopolicy)) fit <- .ame_chain_policy(fit, environment(), ame_unipartite)
		fit <- .custom_gof_warn_kept(fit)
		if (.rho_no_pairs) fit$rho_no_pairs <- TRUE
		fit$call <- mc
		fit$data_print <- .lame_input_print
		fit$call_values <- .lame_call_values

		# bipartite dispatch
	} else if (mode == "bipartite") {
		if (symmetric) {
			.lame_abort(c(
				"A bipartite network cannot be symmetric.",
				"i" = "Drop {.code symmetric = TRUE}, or fit a unipartite network."
			), class = "lame_bad_argument")
		}

		rp <- .lame_rank_pair(R, R_row, R_col)
		R_row <- rp[1L]
		R_col <- rp[2L]

		# a warning of failed custom statistics is kept with the fit that raised it and said for the fit
		# that is returned, which an automatic extension replaces (.custom_gof_keep_warning)
		fit <- .custom_gof_keep_warning(ame_bipartite(
			Y = Y,
			Xdyad = Xdyad,
			Xrow = Xrow,
			Xcol = Xcol,
			rvar = rvar,
			cvar = cvar,
			R_row = R_row,
			R_col = R_col,
			family = family,
			intercept = intercept,
			prior = prior,
			g = g,
			seed = seed,
			nscan = nscan,
			burn = burn,
			odens = odens,
			verbose = verbose,
			gof = gof,
			custom_gof = custom_gof,
			start_vals = start_vals,
			periodic_save = periodic_save,
			out_file = out_file,
			save_interval = save_interval,
			model.name = model.name,
			posterior_opts = posterior_opts,
			use_sparse_matrices = use_sparse_matrices
		))
		if (!isTRUE(.blk$nopolicy)) fit <- .ame_chain_policy(fit, environment(), ame_bipartite)
		fit <- .custom_gof_warn_kept(fit)
		fit$call <- mc
		fit$data_print <- .lame_input_print
		fit$call_values <- .lame_call_values
	}
	fit <- .ame_fit_finish(fit, .blk, .ab_prior_supplied, dropped_actors, constant_covariates, mode, symmetric, nvar,
		rvar, cvar, posterior_opts, want_log_lik, Y, family, log_lik_method, ordinal_cutpoints, dcor)
	# the record of the fit (R/fit_record.R): the model as resolved, the data, the chain and the files
	fit <- .lame_record_write(
		fit, "ame", "mcmc",
		extra = list(intercept = intercept, nvar = nvar, R_row = R_row, R_col = R_col, ordinal_cutpoints = ordinal_cutpoints),
		run = list(seed = if (is.numeric(seed)) seed else fit$call[["seed"]], burn = burn, nscan = nscan, odens = odens),
		files = list(out_file = out_file)
	)
	# plot = TRUE: the fit of one chain is plotted when the run ends, as the pooled fit of several is
	# (.lame_chains_entry); a block of an extension is not
	if (isTRUE(plot) && is.null(.blk)) tryCatch(plot(fit), error = .lame_halt_through(function(e) NULL))

	return(fit)
}


# ame(): arguments of lame() only, given in the dots, are refused
.ame_refuse_lame_args <- function(dot_names) {
	lame_only <- c(
		"dynamic_beta", "dynamic_beta_kind", "dynamic_beta_pool",
		"dynamic_beta_per_actor", "dynamic_ab", "dynamic_uv",
		"time_index", "period_exposure",
		"max_seconds", "checkpoint_path", "checkpoint_every",
		"log_lik_path", "log_lik_chunk_size"
	)
	bad <- intersect(dot_names, lame_only)
	if (length(bad) > 0L) {
		.lame_abort(c(
			"{.arg {bad}} {?is/are} longitudinal-only argument{?s} and not valid for {.fn ame} (cross-sectional).",
			"i" = "Use {.fn lame} with a list of {.val T >= 2} matrices to enable dynamic / time-varying effects."
		))
	}
}

# ame(): a fit by the fast route (method = "als", ame_als()), with the user's call (`mc_full`, the call of
# ame()) so that update() re-evaluates ame(); `mode_arg` and `multistart` are the resolved choices
.ame_als_route <- function(mc_full, mode_arg, multistart, Y, Xdyad, Xrow, Xcol, R, R_row, R_col, family, intercept,
		symmetric, rvar, cvar, nvar, g, bootstrap, bootstrap_type, bootstrap_block_length, bootstrap_seed, verbose, seed,
		dcor, prior, xdyad_expr, family_logical, input_print, call_values) {
	# ordinal is not an ALS family; the ALS driver reports that, so skip the intercept guard
	if (!isTRUE(intercept) &&
			!identical(family, "ordinal") && !identical(family, "ord")) {
		.lame_abort(c(
			"{.fn ame} {.arg method} = {.val als} does not currently support {.code intercept = FALSE}.",
			"i" = "Use {.code method = \"mcmc\"} for a no-intercept fit, or keep the ALS intercept and center covariates as needed."
		), class = "lame_als_model_argument")
	}
	user_args <- setdiff(names(mc_full), "")
	# a switch that turns an additive effect off, and a prior scale of the coefficients, ask for a model
	# this route does not fit (R97, R110a)
	.core_als_refuse_model_args(c(.core_als_effects_off(rvar, cvar, nvar, symmetric), .core_als_g_asked(g, "g" %in% user_args)), "ame")
	# settings of the sampler the user supplied (.core_als_sampler_settings)
	.core_als_ignored_args(user_args, .core_als_forwarded_ame, "ame")
	if (length(family) == 1L && family %in% c("poisson", "pois")) .lame_check_poisson_counts(Y)
	# a two-mode product U G V' with ranks R_row and R_col has rank min(R_row, R_col): the static
	# fast route fits that rank (?ame, argument R_row)
	R_als <- R
	if (!is.null(R_row) || !is.null(R_col)) {
		rp <- .lame_rank_pair(R, R_row, R_col); rr <- rp[1L]; rc <- rp[2L]
		if (rr != rc) .core_als_rank_pair_note(rr, rc)
		R_als <- min(rr, rc)
	}
	# a 2-d dyadic covariate keeps the name of the user's argument, else the default name the
	# samplers give it (R21), not the name of this function's own argument
	if (is.matrix(Xdyad)) Xdyad <- .ae_name_dyad_slice(Xdyad, .ae_dyad_expr_name(xdyad_expr) %||% .lame_default_cov_names(1L, "dyad"))
	fit <- ame_als(
		Y = Y,
		Xdyad = Xdyad,
		Xrow = Xrow,
		Xcol = Xcol,
		R = R_als,
		family = family,
		mode = mode_arg,
		symmetric = symmetric,
		bootstrap = bootstrap,
		bootstrap_type = bootstrap_type,
		bootstrap_block_length = bootstrap_block_length,
		bootstrap_seed = bootstrap_seed,
		multistart = multistart,
		verbose = verbose,
		seed = seed,
		dcor = dcor,
		prior = prior
	)
	# the fit keeps the user's call, so update() re-evaluates ame() and not the inner call
	fit$call <- .lame_call_head(mc_full, "ame")
	# the call records the family a logical network was fitted with, so update() does not ask again
	if (family_logical) fit$call$family <- "binary"
	fit$data_print <- input_print
	fit$call_values <- call_values
	return(fit)
}

# ame(): posterior_opts checked (lame()'s save_UV_draws read as save_UV) and defaulted to keep the effect
# draws, unthinned when the pointwise log-likelihood is asked for (save_log_lik)
.ame_posterior_opts <- function(posterior_opts, R, R_row, R_col, save_log_lik) {
	# warn on unknown posterior_opts keys and accept lame()'s save_UV_draws as an alias for save_UV
	if (!is.null(posterior_opts)) {
		.core_posterior_opts_keys(posterior_opts)
		if (isTRUE(posterior_opts$save_UV_draws)) {
			posterior_opts$save_UV <- TRUE
		}
	}
	# gof(), posterior simulation and the pointwise log-likelihood need the effect
	# draws aligned with BETA; for one network they are small, so keep them by default
	if (is.null(posterior_opts)) {
		uv_rank <- max(c(R, R_row, R_col, 0), na.rm = TRUE)
		posterior_opts <- list(save_UV = uv_rank > 0, save_ab = TRUE, thin_UV = 1L, thin_ab = 1L)
	}

	# the log-likelihood is computed after sampling from the saved draws, so it
	# needs per-iteration U, V, a and b storage
	if (!is.logical(save_log_lik) || length(save_log_lik) != 1L || is.na(save_log_lik)) {
		.lame_abort("{.arg save_log_lik} must be {.code TRUE} or {.code FALSE}.")
	}
	want_log_lik <- save_log_lik
	if (want_log_lik) {
		if (is.null(posterior_opts)) posterior_opts <- list()
		posterior_opts$save_UV <- TRUE
		posterior_opts$save_ab <- TRUE
		# the log-likelihood pairs BETA draw s with effect draw s, so effect storage must not be thinned
		if (!is.null(posterior_opts$thin_UV) && posterior_opts$thin_UV != 1L ||
				!is.null(posterior_opts$thin_ab) && posterior_opts$thin_ab != 1L) {
			cli::cli_warn(c(
				"{.arg save_log_lik} requires unthinned effect draws; overriding {.code thin_UV}/{.code thin_ab} to 1.",
				"i" = "The pointwise log-likelihood pairs each stored BETA draw with its own U/V and a/b draw."
			))
		}
		posterior_opts$thin_UV <- 1L
		posterior_opts$thin_ab <- 1L
	}
	list(posterior_opts = posterior_opts, want_log_lik = want_log_lik)
}

# ame(): the network checked (a matrix of finite values, at least 3 actors per mode, not constant), with the
# ranks and iteration counts, notes on the family and the dyadic correlation; a symmetric network is filled
# from its observed triangle. list of Y, dcor (FALSE when no dyad is observed in both directions) and
# rho_no_pairs
.ame_check_network <- function(Y, Xdyad, Xrow, Xcol, family, mode, symmetric, dcor, intercept, rvar, cvar, R, R_row,
		R_col, g, prior, nscan, burn, odens) {
	if (!is.matrix(Y) && !is.array(Y)) {
		.lame_abort(c(
			"{.arg Y} must be a matrix.",
			"i" = "For a numeric adjacency {.cls data.frame} (e.g. read in with {.fn read.csv}), convert it with {.code as.matrix(Y)}.",
			"i" = "For a long-format edgelist, build the network with {.fn netify::netify} and pass that object directly.",
			"i" = "{.fn as_lame_y} converts {.pkg igraph}/{.pkg network} objects to a lame-ready matrix."
		))
	}
	.lame_require_numeric_Y(Y)
	if (any(is.infinite(Y) | is.nan(Y))) {
		.lame_abort(c(
			"{.arg Y} contains infinite or NaN values.",
			"i" = "Only finite values and {.val NA} (missing) are allowed."
		), class = "lame_bad_argument")
	}
	# symmetric = TRUE requires a symmetric Y; a dyad observed in one cell only has that value in both
	if (isTRUE(symmetric) && nrow(Y) == ncol(Y)) {
		Y <- .lame_symmetric_y(Y)
		# symmetric = TRUE with an asymmetric Xdyad slice gives a non-symmetric predictor,
		# so it is refused; a hole in one triangle is filled from the other in ame_unipartite()
		if (!is.null(Xdyad)) {
			Xd_check <- if (is.matrix(Xdyad)) array(Xdyad, c(dim(Xdyad), 1L)) else Xdyad
			if (length(dim(Xd_check)) == 3L) .lame_check_symmetric_xdyad(Xd_check)
		}
	}
	obs_y <- Y[is.finite(Y)]
	if (length(obs_y) == 0L) {
		.lame_abort("{.arg Y} has no observed (non-missing, finite) values.")
	}
	if (nrow(Y) < 3L || ncol(Y) < 3L) {
		.lame_abort(c(
			"{.arg Y} is too small ({nrow(Y)}x{ncol(Y)}) to fit an AME model.",
			"i" = "At least 3 actors per mode are required."
		))
	}
	# a constant response cannot be fit under any family
	.lame_refuse_constant(obs_y, family)
	.core_check_rank(R, "R", min(nrow(Y), ncol(Y)), null_ok = FALSE)
	# bipartite latent dimensions: U is nA x R_row and V is nB x R_col
	.core_check_rank(R_row, "R_row", nrow(Y))
	.core_check_rank(R_col, "R_col", ncol(Y))
	.core_check_iterations(nscan, burn, odens)
	if (family == "poisson") .lame_check_poisson_counts(obs_y)
	# binary thresholds observed values at zero; binary-looking Y under family = "normal" is pointed
	# at the binary family but not blocked
	.core_response_family_notes(obs_y, family)
	# no dyad observed in both directions: fit as dcor = FALSE, with one notice (R111)
	.rho_no_pairs <- isTRUE(dcor) && mode == "unipartite" && !isTRUE(symmetric) && .lame_no_cell_pairs(Y)
	if (.rho_no_pairs) {
		dcor <- FALSE
		.lame_inform_rho_no_pairs()
	}
	# below 2 percent density few mutual dyads are expected; the note says what that means for rho
	if (family %in% "binary" && isTRUE(dcor) &&
			mode == "unipartite" && !symmetric) {
		dens <- mean(obs_y > 0)
		if (is.finite(dens) && dens < 0.02) {
			cli::cli_warn(c(
				"Network density is {round(100 * dens, 2)}%; the dyadic correlation {.code rho} is informed by the joint pattern of ties within each dyad, and with few mutual dyads mainly by the absence of mutual ties.",
				"i" = .lame_rho_few_mutual_text
			))
		}
	}
	# check Xdyad's actor dimensions before the separation check indexes its slices against Y
	if (!is.null(Xdyad)) {
		dimd_early <- dim(Xdyad)
		if (!is.null(dimd_early) && length(dimd_early) == 3L &&
				(dimd_early[1] != nrow(Y) || dimd_early[2] != ncol(Y))) {
			.lame_abort(c(
				"{.arg Xdyad} dimensions ({dimd_early[1]} x {dimd_early[2]} x {dimd_early[3]}) do not match {.arg Y} ({nrow(Y)} x {ncol(Y)}).",
				"i" = "The dyadic covariate array's first two dimensions must be the actor dimensions of {.arg Y}."
			))
		}
	}
	# separation of the coefficients, read from the data alone as the fast route reads it
	# (.ae_coef_separation): along a separated direction the data do not bound the likelihood, so the
	# posterior there is set by the prior
	if (family %in% "binary" && (!is.null(Xdyad) || !is.null(Xrow) || !is.null(Xcol))) {
		.ame_separation_warn(Y, Xdyad, Xrow, Xcol, intercept, mode, symmetric, g, prior)
	}
	# an exactly symmetric Y under the directed model pushes rho towards one; point at symmetric = TRUE.
	# a normal model with a dyadic correlation that its reciprocity check refuses (ame_unipartite()) gets
	# the refusal, which names the same cure, and no message that announces a fit
	if (!symmetric && mode == "unipartite" && nrow(Y) == ncol(Y) &&
			isTRUE(all.equal(unname(Y), unname(t(Y))))) {
		refused <- identical(family, "normal") && isTRUE(dcor) && tryCatch({
			.ame_check_normal_reciprocity(Y, design_array(Xrow, Xcol, Xdyad, intercept, nrow(Y), warn = FALSE, Y = Y), rvar, cvar, dcor, symmetric, R, family)
			FALSE
		}, lame_improper_normal_reciprocity = function(e) TRUE, error = .lame_halt_through(function(e) FALSE))
		if (!refused) .lame_inform_symmetric_y(dcor)
	}
	.core_burn_note(burn, nscan)
	list(Y = Y, dcor = dcor, rho_no_pairs = .rho_no_pairs)
}

# ame(): the covariates checked (numeric, finite, of the network's dimensions, not entirely missing), a 2-D
# Xdyad wrapped as a one-slice array named after `xdyad_expr` (the expression given as Xdyad), and the
# covariates aligned to Y by actor name when both are named. list of Xdyad, Xrow and Xcol
.ame_check_covariates <- function(Y, Xdyad, Xrow, Xcol, xdyad_expr) {
	.check_cov_finite <- function(x, nm) {
		if (is.null(x)) return(invisible())
		v <- if (is.data.frame(x)) as.matrix(x) else x
		if (!is.numeric(v) && !is.logical(v)) {
			.lame_abort("{.arg {nm}} must be numeric.", class = "lame_bad_argument")
		}
		if (any(is.infinite(v) | is.nan(v))) {
			.lame_abort(c(
				"{.arg {nm}} contains infinite or NaN values.",
				"i" = "Only finite values and {.val NA} are allowed."
			), class = "lame_bad_argument")
		}
		invisible()
	}
	.check_cov_finite(Xrow, "Xrow")
	.check_cov_finite(Xcol, "Xcol")
	.check_cov_finite(Xdyad, "Xdyad")
	# covariates are aligned to Y by actor name below, after Xdyad becomes a 3-D array

	# a 2-D Xdyad matrix is wrapped into a 3-D array with a short message
	if (!is.null(Xdyad)) {
		dimd <- dim(Xdyad)
		if (is.null(dimd) || length(dimd) == 2L) {
			if (is.null(dimd)) {
				.lame_abort(c(
					"{.arg Xdyad} must be a 2-D matrix or 3-D array, not a {.cls {class(Xdyad)[1]}}."
				))
			}
			if (dimd[1] != nrow(Y) || dimd[2] != ncol(Y)) {
				.lame_abort(c(
					"{.arg Xdyad} dimensions ({dimd[1]} x {dimd[2]}) do not match {.arg Y} ({nrow(Y)} x {ncol(Y)})."
				))
			}
			# a variable takes its own name, anything else the default name (one rule with the fast routes)
			xname <- .ae_dyad_expr_name(xdyad_expr)
			if (!is.null(xname)) {
				cli::cli_inform(c(
					"i" = "{.arg Xdyad} was a 2-D matrix; wrapping as {.code array(., dim = c(n, n, 1))} with slice name {.val {xname}}."
				))
			}
			Xdyad <- array(
				Xdyad,
				dim = c(dimd[1], dimd[2], 1L),
				dimnames = list(rownames(Xdyad), colnames(Xdyad), xname %||% .lame_default_cov_names(1L, "dyad"))
			)
			dimd <- dim(Xdyad)
		} else if (length(dimd) != 3L) {
			.lame_abort(c(
				"{.arg Xdyad} must be a 3-dimensional array ({nrow(Y)} x {ncol(Y)} x p).",
				"i" = "Got a {length(dimd)}-D object; wrap a single covariate as {.code array(x, dim = c(n, n, 1))}."
			))
		}
		if (dimd[1] != nrow(Y) || dimd[2] != ncol(Y)) {
			.lame_abort(c(
				"{.arg Xdyad} dimensions ({dimd[1]} x {dimd[2]} x {dimd[3]}) do not match {.arg Y} ({nrow(Y)} x {ncol(Y)})."
			))
		}
	}
	# nodal covariates need one row per actor
	if (!is.null(Xrow) && !is.null(dim(Xrow)) && nrow(Xrow) != nrow(Y)) {
		.lame_abort(c(
			"{.arg Xrow} has {nrow(Xrow)} rows but {.arg Y} has {nrow(Y)} row actors.",
			"i" = "{.arg Xrow} needs exactly one row per row actor of {.arg Y}."
		))
	}
	if (!is.null(Xcol) && !is.null(dim(Xcol)) && nrow(Xcol) != ncol(Y)) {
		.lame_abort(c(
			"{.arg Xcol} has {nrow(Xcol)} rows but {.arg Y} has {ncol(Y)} column actors.",
			"i" = "{.arg Xcol} needs exactly one row per column actor of {.arg Y}."
		))
	}
	# align covariates to Y by actor name when both are named: permuted inputs are
	# reordered, mismatched actors abort, unnamed inputs stay positional
	.align_idx <- function(have, want, what) {
		if (is.null(have) || is.null(want)) return(NULL)
		if (length(have) != length(want) || identical(have, want)) return(NULL)
		# default sequential rownames ("1", "2", ...) are not real names
		if (identical(have, as.character(seq_along(have)))) return(NULL)
		if (setequal(have, want)) return(match(want, have))
		.lame_abort(c(
			"{.arg {what}} carries actor names that do not match {.arg Y}'s.",
			"i" = "Covariates are aligned to {.arg Y} by name; rename {.arg {what}} to match, or drop its dimnames to force positional alignment."
		))
	}
	if (!is.null(Xdyad) && length(dim(Xdyad)) == 3L) {
		ir <- .align_idx(dimnames(Xdyad)[[1]], rownames(Y), "Xdyad")
		jc <- .align_idx(dimnames(Xdyad)[[2]], colnames(Y), "Xdyad")
		if (!is.null(ir) || !is.null(jc)) {
			Xdyad <- Xdyad[ir %||% seq_len(dim(Xdyad)[1L]),
				jc %||% seq_len(dim(Xdyad)[2L]), , drop = FALSE]
			cli::cli_inform(c(
				"i" = "Reordered {.arg Xdyad} to match {.arg Y}'s actor order (aligned by dimnames)."
			))
		}
	}
	if (!is.null(Xrow) && !is.null(dim(Xrow))) {
		ir <- .align_idx(rownames(Xrow), rownames(Y), "Xrow")
		if (!is.null(ir)) {
			Xrow <- Xrow[ir, , drop = FALSE]
			cli::cli_inform(c(
				"i" = "Reordered {.arg Xrow} to match {.arg Y}'s actor order (aligned by rownames)."
			))
		}
	}
	if (!is.null(Xcol) && !is.null(dim(Xcol))) {
		ir <- .align_idx(rownames(Xcol), colnames(Y), "Xcol")
		if (!is.null(ir)) {
			Xcol <- Xcol[ir, , drop = FALSE]
			cli::cli_inform(c(
				"i" = "Reordered {.arg Xcol} to match {.arg Y}'s column actor order (aligned by rownames)."
			))
		}
	}
	# an entirely-NA covariate cannot be identified
	.check_all_na_cov <- function(x, nm) {
		if (is.null(x)) return(invisible())
		if (length(dim(x)) == 3L) {
			bad <- which(apply(x, 3L, function(s) all(is.na(s))))
		} else if (!is.null(dim(x))) {
			bad <- which(apply(x, 2L, function(cc) all(is.na(cc))))
		} else {
			return(invisible())
		}
		if (length(bad) > 0L) {
			.lame_abort(c(
				"{.arg {nm}} covariate{?s} {.val {bad}} {?is/are} entirely NA.",
				"i" = "An all-NA covariate cannot be identified; drop it or supply values."
			))
		}
		invisible()
	}
	.check_all_na_cov(Xdyad, "Xdyad")
	.check_all_na_cov(Xrow, "Xrow")
	.check_all_na_cov(Xcol, "Xcol")
	list(Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol)
}

# ame(): actors with no observed cell and covariates constant over the observed cells left out
# (R/empty_actors.R), and the distinct node covariates of a symmetric model merged into Xrow
# (R/design_array.R). list of Y, the covariates, dropped_actors and constant_covariates
.ame_drop_empty <- function(Y, Xdyad, Xrow, Xcol, mode, symmetric, intercept, R, R_row, R_col) {
	# an actor with no observed cell, once covariate missingness is carried into Y, leaves the fit
	dropped <- .lame_drop_empty_actors(
		Y,
		Xdyad,
		Xrow,
		Xcol,
		identical(mode, "bipartite"),
		symmetric,
		longitudinal = FALSE,
		intercept = intercept
	)
	# a covariate constant over the observed cells is the intercept's and is dropped (R/empty_actors.R)
	if (!is.null(dropped$constant)) {
		Xdyad <- dropped$Xdyad
		Xrow <- dropped$Xrow
		Xcol <- dropped$Xcol
	}
	if (!is.null(dropped$dropped)) {
		Y <- dropped$Y
		Xdyad <- dropped$Xdyad
		Xrow <- dropped$Xrow
		Xcol <- dropped$Xcol
		for (rr in c("R", "R_row", "R_col")) {
			rv <- get(rr, inherits = FALSE)
			if (!is.null(rv) && rv >= min(dim(Y))) {
				.lame_abort(
					"{.arg {rr}} = {rv} must be smaller than the network dimension ({min(dim(Y))}) once the actors without an observed cell are left out."
				)
			}
		}
	}
	dropped_actors <- dropped$dropped
	constant_covariates <- dropped$constant
	rm(dropped)
	# a symmetric model uses each distinct node covariate of Xrow and Xcol once, under a unique
	# name; when Xcol adds one or a name repeats, Xrow carries the merged set from here on
	# (R/design_array.R). both are checked and aligned to Y's actors above
	if (isTRUE(symmetric) && identical(mode, "unipartite") && !(is.null(Xrow) && is.null(Xcol))) {
		sym_cov <- .lame_symmetric_node_covariates(
			if (!is.null(Xrow)) list(as.matrix(Xrow)),
			if (!is.null(Xcol)) list(as.matrix(Xcol))
		)
		if (sym_cov$changed) {
			Xrow <- sym_cov$X[[1L]]
			Xcol <- NULL
		}
	}
	list(Y = Y, Xdyad = Xdyad, Xrow = Xrow, Xcol = Xcol, dropped_actors = dropped_actors,
		constant_covariates = constant_covariates)
}

# ame(): the prior list checked (known_prior, numeric entries the model reads; no Suv0 where the model has no
# such prior), the periodic-save arguments checked and the statements on the effects prior given. TRUE when
# an effects prior (Sab0, eta0 or etaab) is supplied
.ame_check_prior <- function(prior, known_prior, family, mode, symmetric, R, rvar, cvar, nvar, .ame_prior_carried,
		periodic_save, out_file) {
	if (isTRUE(symmetric) && identical(mode, "unipartite") && is.list(prior)) .lame_refuse_symmetric_suv0(prior)
	if (!isTRUE(symmetric) && identical(mode, "unipartite") && is.list(prior) && (is.null(R) || R < 1L)) {
		.lame_refuse_unused_suv0(prior, "the model has no multiplicative effects (R = 0)")
	}
	# warn on unrecognised prior-list keys
	if (!.ame_prior_carried && length(prior) > 0L && !is.null(names(prior))) {
		.core_prior_unknown_keys(prior, known_prior, "ame")
		# an entry the model does not read is refused, never taken and ignored
		.core_prior_unused(prior, list(
			additive = if (isTRUE(symmetric) && identical(mode, "unipartite")) isTRUE(nvar) else isTRUE(rvar) || isTRUE(cvar),
			noise = family %in% c("normal", "poisson"),
			split_move = !is.null(R) && R > 0 && identical(mode, "unipartite"),
			binary_move = identical(family, "binary"),
			ordinal_move = identical(family, "ordinal")
		))
		non_num <- intersect(
			names(prior)[!vapply(prior, is.numeric, logical(1))],
			setdiff(known_prior, c("uv_split_move", "ordinal_scale_move", "binary_scale_move"))
		)
		if (length(non_num) > 0L) {
			.lame_abort(c(
				"{.arg prior} element{?s} {.val {non_num}} must be numeric.",
				"i" = "Got class{?es}: {.cls {vapply(prior[non_num], function(x) class(x)[1], character(1))}}."
			), class = "lame_bad_argument")
		}
		.core_prior_switches(prior)
	}
	.core_periodic_save_check(periodic_save, out_file)

	# a supplied effects prior (Sab0, eta0 or etaab) means the effect variances are reported under it
	.ab_prior_supplied <- .lame_ab_prior_given(prior)
	for (st_ in .lame_ab_statements(list(
		family = family,
		mode = mode[1L],
		prior_supplied = .ab_prior_supplied
	))) {
		cli::cli_inform(c("i" = "{st_}"))
	}
	.ab_prior_supplied
}

# ame(): the fields every sampler fit of ame() carries: the effects-prior flag, the actors and covariates left
# out, the coefficient prior, the margins, the indices of the saved effect draws and, when asked for, the
# pointwise log-likelihood
.ame_fit_finish <- function(fit, .blk, .ab_prior_supplied, dropped_actors, constant_covariates, mode, symmetric, nvar,
		rvar, cvar, posterior_opts, want_log_lik, Y, family, log_lik_method, ordinal_cutpoints, dcor) {
	if (!isTRUE(.blk$record)) fit$chain_summary <- NULL
	# effects-prior flag for the reporting methods
	fit$prior_supplied <- .ab_prior_supplied
	fit <- .lame_with_dropped(fit, dropped_actors, constant_covariates)
	fit$coefficient_prior <- if (identical(mode, "bipartite")) {
		list(
			kind = "independent_fixed", description = "Regression coefficients have independent N(0, g * s20) priors, with fixed s20 = prior$s20 (default 1 on the latent scale of the binary, ordinal and Poisson families, the variance of the response for the normal family)."
		)
	} else {
		list(
			kind = "single_design", description = "Regression coefficients have a zero-mean design-based Gaussian g-prior, independent of residual s2, with a proportional numerical ridge and additional intercept variance."
		)
	}
	if (.lame_level_free(family, "intercept" %in% colnames(fit$BETA))) {
		fit$coefficient_prior$description <- paste(
			fit$coefficient_prior$description,
			"The intercept has a flat prior, and the slopes the marginal of that prior."
		)
	}

	# coefficient-row indices of independently thinned saved blocks; the symmetric sampler uses nvar for both margins
	fit$rvar <- if (symmetric && mode == "unipartite") nvar else rvar
	fit$cvar <- if (symmetric && mode == "unipartite") nvar else cvar
	if (!is.null(fit$a_samples) || !is.null(fit$b_samples))
		fit$ab_draw_index <- seq_len(ncol(fit$a_samples %||% fit$b_samples)) * (posterior_opts$thin_ab %||% 1L)
	if (!is.null(fit$U_samples))
		fit$uv_draw_index <- seq_len(dim(fit$U_samples)[3L]) * (posterior_opts$thin_UV %||% 1L)

	# observed marginal scores, or explicitly approximate ones; LOO/WAIC eligibility is recorded separately
	if (want_log_lik) {
		# cells left unobserved for a missing covariate are not scored
		Y_scored <- Y
		if (is.matrix(fit$Y) && identical(dim(fit$Y), dim(Y))) Y_scored[is.na(fit$Y)] <- NA
		fit$log_lik <- .ame_compute_log_lik_post_hoc(fit, Y = Y_scored, family = family, method = log_lik_method)
		fit$log_lik_method <- log_lik_method
		fit$log_lik_index <- .lame_score_index(Y_scored, identical(mode, "bipartite"), symmetric)
		fit$log_lik_contract <- .lame_score_contract(
			family,
			fit$log_lik_method,
			ordinal_cutpoints,
			identical(mode, "bipartite"),
			symmetric,
			dcor,
			fit$log_lik_index,
			if ("rho" %in% colnames(fit$VC)) fit$VC[, "rho"] else NULL
		)
	}

	fit
}

# per-iteration observed marginal scores from matched saved draws of every active block
#' @noRd
.ame_compute_log_lik_post_hoc <- function(fit, Y, family, method = "observed_exact") {
	.lame_validate_score_request(family, fit$ordinal_cutpoints, method, TRUE)
	if (is.null(fit$BETA) || is.null(fit$VC)) {
		cli::cli_warn(c("Cannot compute log_lik: BETA / VC missing from fit."))
		return(NULL)
	}
	n_iter <- nrow(fit$BETA)
	# a symmetric relation is scored once per unordered dyad
	bip <- identical(fit$mode, "bipartite") || (is.null(fit$mode) && nrow(Y) != ncol(Y))
	if (family %in% "binary") Y <- 1 * (Y > 0)
	index <- .lame_score_index(Y, bip, isTRUE(fit$symmetric))
	obs_idx <- index[, 1L] + (index[, 2L] - 1L) * nrow(Y)
	n_obs <- length(obs_idx)
	if (n_obs == 0L) return(NULL)
	n_a <- nrow(Y); n_b <- ncol(Y)
	ve_col <- match("ve", colnames(fit$VC))
	if (is.na(ve_col)) .lame_abort("Post-hoc scoring requires named observation variance draws.")
	beta_names <- colnames(fit$BETA)
	has_intercept <- !is.null(beta_names) && beta_names[1] == "intercept"
	# active latent factors need matched saved U and V draws
	have_U <- !is.null(fit$U_samples) && !is.null(fit$V_samples)
	# Xdyad is stored on fit$X when ame() saves the call arguments; otherwise rebuilt from the call
	X <- fit[["X"]]
	ll <- matrix(NA_real_, nrow = n_iter, ncol = n_obs)
	# linear predictor for draw s
	compute_eta_draw <- function(s) {
		beta_s <- if (length(dim(fit$BETA)) == 3L) fit$BETA[s, , 1] else fit$BETA[s, ]
		eta_s <- matrix(0, n_a, n_b)
		if (is.null(X)) {
			if (has_intercept) eta_s <- eta_s + beta_s[1]
			if (length(beta_s) > as.integer(has_intercept)) .lame_abort("Post-hoc scoring requires the fitted design array.")
		} else {
			Xarr <- if (length(dim(X)) == 3L) X else array(X, c(n_a, n_b, 1L))
			p_x <- dim(Xarr)[3L]
			p_b <- length(beta_s)
			if (p_b == p_x) {
				# BETA columns match the design slices 1:1; slice 1 is the intercept when present
				for (k in seq_len(p_x)) {
					eta_s <- eta_s + beta_s[k] * Xarr[, , k]
				}
			} else {
				# symmetric fits store one coefficient per nodal covariate while the design keeps
				# row and column slices: [intercept | row | col | dyad] vs [intercept | node | dyad]
				ic <- as.integer(has_intercept)
				pr <- p_x - p_b
				pd <- p_b - ic - pr
				if (pr >= 0 && pd >= 0) {
					if (ic) eta_s <- eta_s + beta_s[1] * Xarr[, , 1]
					for (j in seq_len(pr)) {
						eta_s <- eta_s + beta_s[ic + j] *
							(Xarr[, , ic + j] + Xarr[, , ic + pr + j])
					}
					for (k in seq_len(pd)) {
						eta_s <- eta_s + beta_s[ic + pr + k] *
							Xarr[, , ic + 2L * pr + k]
					}
				} else .lame_abort("Saved coefficients cannot be mapped to the fitted design array.")
			}
		}
		# every active block needs the draw that belongs to BETA[s, ]
		match_draw <- function(ids, count, block) {
			if (is.null(ids)) ids <- if (count == n_iter) seq_len(count) else integer(0)
			k <- match(s, ids)
			if (is.na(k) || k > count) .lame_abort("Post-hoc scoring requires matched {block} draws; refit with {.code save_log_lik = TRUE}.")
			k
		}
		actor_draw <- function(name, active, size) {
			if (!active) return(rep(0, size))
			x <- fit[[name]]
			if (is.null(x) || nrow(x) != size) .lame_abort("Post-hoc scoring requires saved draws for each active actor margin.")
			k <- match_draw(fit$ab_draw_index, ncol(x), "actor")
			x[, k]
		}
		ractive <- isTRUE(fit$rvar) || (is.null(fit$rvar) && any(fit$APM != 0))
		cactive <- isTRUE(fit$cvar) || (is.null(fit$cvar) && any(fit$BPM != 0))
		a_s <- actor_draw("a_samples", ractive, n_a)
		b_s <- if (isTRUE(fit$symmetric)) a_s else actor_draw("b_samples", cactive, n_b)
		eta_s <- eta_s + outer(a_s, b_s, "+")
		rank_active <- if (bip && !is.null(fit$R_row) && !is.null(fit$R_col)) {
			fit$R_row > 0L && fit$R_col > 0L
		} else if (!is.null(fit$R)) fit$R > 0L else
			!is.null(fit[["U"]]) && length(dim(fit[["U"]])) >= 2L && dim(fit[["U"]])[2L] > 0L
		if (rank_active) {
			if (!have_U) .lame_abort("Post-hoc scoring requires matched saved U/V draws; refit with save_log_lik = TRUE.")
			k <- match_draw(fit$uv_draw_index, dim(fit$U_samples)[3L], "factor")
			if (dim(fit$V_samples)[3L] < k) .lame_abort("Post-hoc scoring requires matched saved V draws.")
			U_s <- matrix(fit$U_samples[, , k], n_a, dim(fit$U_samples)[2L])
			V_s <- matrix(fit$V_samples[, , k], n_b, dim(fit$V_samples)[2L])
			if (bip) {
				if (is.null(fit$G_samples) || dim(fit$G_samples)[3L] < k)
					.lame_abort("Post-hoc bipartite scoring requires matched saved interaction-matrix draws.")
				G_s <- matrix(fit$G_samples[, , k], dim(fit$G_samples)[1L], dim(fit$G_samples)[2L])
				eta_s <- eta_s + U_s %*% G_s %*% t(V_s)
			} else eta_s <- eta_s + tcrossprod(U_s, V_s)
			# less the average the draw's reported intercept carries (fit$UV_MEAN)
			eta_s <- eta_s - .lame_uv_mean_at(fit, s, 1L)
		}
		if (isTRUE(fit$symmetric)) eta_s <- (eta_s + t(eta_s)) / 2
		eta_s
	}
	# per-iteration pointwise log density by family
	y_obs <- Y[obs_idx]
	for (s in seq_len(n_iter)) {
		eta_s <- compute_eta_draw(s)
		ve_s <- fit$VC[s, ve_col]
		eta_obs <- eta_s[obs_idx]

		if (family == "normal") {
			ve_s <- fit$VC[s, ve_col]
			if (!is.finite(ve_s) || ve_s <= 0) {
				.lame_abort("Normal log-likelihood requires a finite positive residual variance.")
			}
			ll[s, ] <- stats::dnorm(
				y_obs,
				mean = eta_obs,
				sd = sqrt(ve_s),
				log = TRUE
			)
		} else if (family == "binary") {
			ll[s, ] <- .binary_pointwise_loglik(y_obs, eta_obs)
		} else if (family == "poisson") {
			if (!"ve" %in% colnames(fit$VC))
				.lame_abort("Poisson post-hoc scoring requires named observation variance draws.")
			ll[s, ] <- .lame_pois_marginal_loglik(round(y_obs), eta_obs, fit$VC[s, "ve"])
		} else if (family == "ordinal" && identical(fit$ordinal_cutpoints, "explicit")) {
			levels <- fit$ordinal_levels
			if (length(levels) > 2L && (is.null(fit$ALPHA) || nrow(fit$ALPHA) != n_iter || ncol(fit$ALPHA) != length(levels) - 2L))
				.lame_abort("Explicit ordinal scoring requires ALPHA rows matched to each coefficient draw.")
			alpha <- if (length(levels) == 2L) 0 else c(0, fit$ALPHA[s, ])
			ll[s, ] <- .lame_explicit_ordinal_loglik(y_obs, eta_obs, alpha, levels)
		} else if (family == "ordinal") {
			ll[s, ] <- .ordinal_pointwise_loglik(y_obs, eta_obs)
		}
	}
	ll
}

# the one refusal of an outcome that is not numbers (numeric or logical), for the fits and gof_stats()
.lame_require_numeric_Y <- function(Y) {
	if (!is.numeric(Y) && !is.logical(Y)) {
		.lame_abort(c(
			"{.arg Y} must be numeric.",
			"i" = "Character input usually means an edgelist rather than an adjacency matrix; build the network with {.fn netify::netify} instead."
		), class = "lame_bad_argument")
	}
	invisible(Y)
}
