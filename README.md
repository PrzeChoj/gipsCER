# gipsCER

`gipsCER` scores symmetric color elimination-regular (symCER) Gaussian graphical models and estimates their covariance and precision matrices. This example selects a model for three variables under equal prior model probabilities.

```r
library(gipsCER)

Z <- rbind(c(1, 2, 0), c(0, 1, -1))  # observations with known mean zero
n <- nrow(Z)
S <- crossprod(Z) / n
models <- enumerate_symcer_models(S, n, delta = 3, D = diag(3))
best <- models[which.max(models$log_ratio), ]

# Fit in the vertex order returned by the search.
o <- best$vertex_order[[1]]
v <- best$vertex_colors[[1]][o]
E <- best$edge_colors[[1]][o, o]
model <- symcer_model(match(v, unique(v)), E)
fit <- fit_symcer(model, S[o, o])

# Return both matrices to the original variable order.
back <- order(o)
Sigma <- fit$Sigma[back, back]
K <- fit$K[back, back]
```

Of the 37 models, the selected one has a single edge between variables 1 and 2. Variables 2 and 3 share a vertex color, giving `K[2, 2] = K[3, 3] = 2`.
