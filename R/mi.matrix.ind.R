####### Create indicator matrix for mi #########
mi.matrix.ind <- function(primdata){
pred_vars <- setdiff(names(primdata), "Time")

# Create predictor matrix
n <- length(pred_vars)

predM <- matrix(
  1,
  nrow = n,
  ncol = n,
  dimnames = list(pred_vars, pred_vars)
)

# Exclude each variable from predicting itself
diag(predM) <- 0

return(predM)
}
