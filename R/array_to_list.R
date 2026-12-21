# a 3-d array (actors by actors by periods) as a list of period matrices, each with the actors of its period
.lame_array_to_list <- function(arrayObj, actorList, sliceLabel) {
	list_obj <- lapply(1:dim(arrayObj)[3], function(t) {
		actor_t <- actorList[[t]]
		all_actors <- rownames(arrayObj)
		if (is.null(all_actors)) {
			all_actors <- 1:nrow(arrayObj)
		}
		actor_indices <- match(actor_t, all_actors)
		actor_indices <- actor_indices[!is.na(actor_indices)]

		mat <- arrayObj[actor_indices, actor_indices, t, drop = FALSE]
		mat <- array(mat, dim(mat)[1:2], dimnames(mat)[1:2])
		rownames(mat) <- colnames(mat) <- actor_t[actor_t %in% all_actors]
		diag(mat) <- NA
		return(mat) })
	names(list_obj) <- sliceLabel
	return(list_obj)
}
