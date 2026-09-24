method <- "tmle-superlearner-prescreen"

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

result <- one_sim(n1 = 100, control_ratio = 2, 
                    imbalance_type = "latent_shift",
                    shift_latent = 1, 
                    diff_var = "X3", diff_val = 0,
                    trt_eff = 2,
                    prog = "(X1 == 'N') + 0.7*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9",
                    prog_var = c("X1", "X2", "X3", "X4", "X9"),
                    p = 30,
                    nlats = 3,
                    lcor = 0.30,
                    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
                    hetero = FALSE,
                    hetero_var = "X3",
                    hetero_eff = 0.5,
                    nfolds = 3, seed = 1,
                    method = method)

