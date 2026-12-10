test_that("every site is ranked once, with the documented columns", {
  prob = toy_problem()
  out = rank_sites(prob$species, prob$env, min_sites = 0)

  expect_named(out, c("site", "rank", "loss", "weight"))
  expect_equal(out$rank, 1:12)
  expect_setequal(out$site, rownames(prob$species))
  expect_true(all(out$loss >= 0))
})

test_that("near-duplicate sites are not both picked early", {
  # two environmental clumps, all species everywhere: the best two sites are
  # one from each clump
  set.seed(5)
  ids = sprintf("s%d", 1:6)
  centres = rbind(matrix(0, 3, 2), matrix(10, 3, 2))
  env = centres + matrix(rnorm(12, sd = 0.1), 6, dimnames = list(ids, NULL))
  species = matrix(1, 6, 2, dimnames = list(ids, NULL))

  out = rank_sites(species, env, min_sites = 0)

  expect_equal(sort(as.integer(substr(out$site[1:2], 2, 2)) > 3), c(FALSE, TRUE))
})

test_that("the only holder of a species outranks a redundant neighbour", {
  ids = c("a", "b", "far1", "far2", "far3")
  env = rbind(a = c(0, 0), b = c(0.01, 0), far1 = c(5, 5), far2 = c(-5, 5), far3 = c(5, -5))
  species = cbind(common = rep(1, 5), only_b = c(0, 1, 0, 0, 0))
  rownames(species) = ids

  out = rank_sites(species, env, min_sites = 0)

  expect_lt(out$rank[out$site == "b"], out$rank[out$site == "a"])
})

test_that("a higher weight keeps an otherwise identical site longer", {
  prob = toy_problem(seed = 6)
  prob$env["s02", ] = prob$env["s01", ]
  prob$species["s02", ] = prob$species["s01", ]

  plain = rank_sites(prob$species, prob$env, min_sites = 0)
  favoured = rank_sites(prob$species, prob$env, weights = c(s02 = 3), min_sites = 0)

  expect_lt(favoured$rank[favoured$site == "s02"], favoured$rank[favoured$site == "s01"])
  expect_equal(favoured$weight[favoured$site == "s02"], 3)
  expect_true(all(plain$weight == 1))
})

test_that("rows of env may be in a different order from species", {
  prob = toy_problem()
  shuffled = prob$env[sample(nrow(prob$env)), ]

  expect_equal(rank_sites(prob$species, shuffled, min_sites = 0),
               rank_sites(prob$species, prob$env, min_sites = 0))
})

test_that("species held by no site are ignored", {
  prob = toy_problem()
  extra = cbind(prob$species, empty = 0)
  expect_equal(rank_sites(extra, prob$env, min_sites = 0),
               rank_sites(prob$species, prob$env, min_sites = 0))
})

test_that("a floor that cannot be kept gives a warning", {
  prob = toy_problem()
  expect_warning(rank_sites(prob$species, prob$env, min_sites = 100), "min_sites")
})

test_that("bad input is rejected", {
  prob = toy_problem()
  species = prob$species

  expect_error(rank_sites(species, prob$env[-1, ]), "same sites")
  bad_env = prob$env
  bad_env[1, 1] = NA
  expect_error(rank_sites(species, bad_env), "missing")
  expect_error(rank_sites(species, prob$env, weights = c(s01 = 0)), "positive")
  expect_error(rank_sites(species, prob$env, weights = c(nope = 2)), "unknown")
  expect_error(rank_sites(species, prob$env, weights = 2), "named")
  expect_error(rank_sites(species * 0, prob$env), "no species")
  unnamed = species
  rownames(unnamed) = NULL
  expect_error(rank_sites(unnamed, prob$env), "row names")
  expect_error(rank_sites(species, prob$env, q = 0), "`q`")
})

test_that("a dense clump does not crowd out the environmental extremes", {
  # README: sites should explore environmental space rather than cluster
  set.seed(1)
  ids = c(paste0("c", 1:8), "lo", "hi")
  env = matrix(c(rnorm(8, 0, 0.05), -3, 3), dimnames = list(ids, NULL))
  species = matrix(1, 10, 1, dimnames = list(ids, NULL))

  top3 = rank_sites(species, env)$site[1:3]

  expect_true(all(c("lo", "hi") %in% top3))
  expect_equal(sum(startsWith(top3, "c")), 1)
})

test_that("top sites span each species' range and are spread evenly", {
  # README: the top N should capture environmental variation for every species.
  # Compare with random subsets of the same size.
  prob = toy_problem(n_sites = 30, n_species = 4, n_env = 2, seed = 3)
  d = as.matrix(dist(whiten(prob$env, q = 1)))
  held = prob$species > 0
  span = function(top) mean(vapply(seq_len(ncol(held)), function(s) {
    h = rownames(held)[held[, s]]
    k = intersect(h, top)
    if (length(k) < 2) 0 else max(d[k, k]) / max(d[h, h])
  }, numeric(1)))
  evenness = function(top) {
    nn = d[top, top]
    diag(nn) = Inf
    m = apply(nn, 1, min)
    1 - stats::sd(m) / mean(m)
  }

  top = rank_sites(prob$species, prob$env, q = 1)$site[1:8]
  set.seed(10)
  random = replicate(200, sample(rownames(d), 8), simplify = FALSE)

  expect_gt(span(top), stats::quantile(vapply(random, span, numeric(1)), 0.9))
  expect_gt(evenness(top), stats::quantile(vapply(random, evenness, numeric(1)), 0.9))
})

test_that("the example data match their documentation", {
  expect_equal(dim(example_species), c(30L, 5L))
  expect_equal(rownames(example_species), rownames(example_env))
  expect_equal(colnames(example_env), c("temp_mean", "temp_max", "precip"))
  expect_true(all(example_species %in% c(0, 1)))
  expect_gt(sum(example_species[, "rare"]), 0)
  # two correlated temperature variables + precipitation -> two whitened axes
  expect_equal(ncol(whiten(example_env, q = 0.9)), 2)
})

test_that("cumulative loss is the coverage of the top k, reaching one per species", {
  # README: loss column interpretation. Coverage of a set S is, summed over
  # species, the mean over the species' sites of the similarity to the closest
  # site in S that holds it.
  out = rank_sites(example_species, example_env)
  K = similarity(whiten(example_env, q = 0.9))
  P = example_species
  coverage = function(S) sum(vapply(seq_len(ncol(P)), function(s) {
    h = which(P[, s] > 0)
    k = intersect(h, S)
    if (length(k) == 0) 0 else mean(apply(K[h, k, drop = FALSE], 1, max))
  }, numeric(1)))
  top = match(out$site, rownames(P))

  for (k in c(1, 3, 10, 30)) {
    expect_equal(sum(out$loss[seq_len(k)]), coverage(top[seq_len(k)]), info = k)
  }
  expect_equal(sum(out$loss), ncol(P))
})
