# `siteselector`: optimal sampling point selection for multi-species environmental analyses

Many analyses in plant ecology and genetics involve associating variation in
something (trait values, allele frequencies, etc) with environmental variation.
Obviously, our ability to do so is highly dependent on sampling to maximise
statistical power: we would like sites that evenly explore environmental space,
rather than cluster around easy locations, spend excessive effort over large
areas with little environmental variation, or produce sampling patterns that
make certain environmental variables more difficult to disentangle from each
other or from geographic effects.

For a single species, one can imagine reasonably straightforward approaches to
form groups of sites that are more or less redundant, and then to select an
easy or most valuable site among these. Doing so independently across many
species would select independent "Top N" lists of sites for each species, with
considerable mismatch between species. Therefore, we need an algorithm that
picks the optimal sites jointly across all species at once. Specifically, we
want to rank all sites such that, for any given number of sampled sites, the
top N sites are those that maximise how well environmental variation is
captured across all species.

Our algorithm works through backwards selection on environmental redundancy: we
iteratively remove the site that minimises the loss of coverage in decorrelated
environmental space. To do so, we first compute a decorrelated environmental
space (effectively the leading PCs of the input environmental matrix). Starting
with all sites included, we then iteratively pick the most redundant remaining
site, forming a ranking from most redundant to least. At each step, we ask how
much coverage of the decorrelated environmental space would be lost if we
removed each site, summing over all species present, and remove the site with
the least coverage lost. Thus, a site is more redundant the fewer species it
has, and the closer it is to other sites environmentally and in species
composition. 

Optionally, we can give each site a weight, such that we bias towards keeping a
certain set of sites (e.g. established or easier to access sites). We can also
deliberately keep less-than-optimal sites to maintain some minimum number of
sites per species, by picking the most redundant site that would not reduce a
species below some threshold number of sites. Importantly, this is a ranking
rather than a selection of sites that satisfactorily captures the overall
variation in the environment. Therefore, it is up to the user to define a
number of top sites at which to make selections, balancing environmental
breadth with collection effort. This algorithm only provides an approximately
optimal list of sites, for any number of top sites.


This approach can be visualised below: we start with 30 sites occupying an
environmental space, and find the most redundant by the measure described
above. We remove this site, and it becomes the lowest-ranked site. This happens
iteratively until there are no sites left.

![site selection appraoach](.example_animation.gif)

## Installation

Use `remotes::install_github("gekkonid/siteselector")`. 

## Method

Let $P$ be the sites-by-species matrix ($n \times m$), with each row describing
presence/absence of all species at a site. Let $H_s = \{i : P_{is} = 1\}$ be
the sites at which species $s$ occurs. Let $X$ be the sites-by-environment
matrix ($n \times p$), where each row describes a site across all environmental variables.

1. *Environmental space:* Each environmental variable (columns of $X$) is
   standardised and rotated onto its principal components. The leading
   components explaining at least a proportion $q$ (default 0.9) of the total
   variance are kept, and divided by their standard deviations, giving whitened
   environmental axes $z_i$, with $d_{ij} = \lVert z_i - z_j \rVert$ the
   Euclidean distance between sites $i$ and $j$. This ensures that correlated
   variables do not count multiple times, and variable units do not matter.

2. *Similarity:* Let $\sigma_0$ be the median distance from each site to its
   nearest neighbour, and $\sigma_\ell = 2^\ell \sigma_0$ for $\ell = 0, \dots,
   L$, up to the largest distance between any two sites. Similarity averages
   Gaussian kernels over these scales:

   $$K_{ij} = \frac{1}{L+1} \sum_{\ell=0}^{L} \exp\left(-\frac{d_{ij}^2}{2\sigma_\ell^2}\right)$$

   The broad scales make the top few sites span the entire environmental range,
   and increasingly finer scales make subsequent sites fill environmental space
   evenly.

3. *Coverage:* The coverage of a set of sites $S$ is, for each species, the
   mean over its sites of the similarity to the closest site in $S$
   that also contains it, summed over species:

   $$F(S) = \sum_{s=1}^{m} \frac{1}{|H_s|} \sum_{h \in H_s} \max_{r \in S \cap H_s} K_{hr}$$

   with the maximum over an empty set taken as 0. Each species contributes
   between 0 and 1 whatever its number of sites, so $F$ of all sites is $m$.

4. *Backward elimination:* Starting from $S$ = all sites, the loss of each
   retained site is $\ell(p \mid S) = F(S) - F(S \setminus \{p\})$. The site
   minimising $w_p \, \ell(p \mid S)$ is removed, where $w_p$ is its weight
   (default 1; `weights=...` in `rank_sites()`). With `min_sites` $= f$, only sites whose removal leaves every
   species they hold with at least $f$ retained sites are eligible; once no site
   is eligible this constraint is abandoned. This repeats until one site
   remains. The ranking is the reverse of the removal order, so rank 1 is
   the last site standing. Ties are broken by row order.

`rank_sites()` reports the unweighted loss $\ell$ of each site at the moment it
was removed. Because each removal lowers coverage by exactly that amount, the
coverage of the top $k$ sites is the sum of the first $k$ losses, and the
losses sum to $m$.

## Worked example

The package includes a simulated dataset: 30 candidate sites (`example_env`)
falling in five environmental clusters (i.e. clumped regional sampling), and
the presence of five species (`example_species`) drawn independently over these
sites. The environment has three variables, two of which are strongly
correlated, so these variables reduce to two whitened axes. This is the dataset
shown in the animation above.

```r
library(siteselector)
colSums(example_species)
#> common_a common_b    mid_a    mid_b     rare
#>       27       23       14        6        2

ranked = rank_sites(example_species, example_env)
head(ranked, 8)
#>   site rank       loss weight
#> 1  s05    1 2.05084441      1
#> 2  s20    2 0.93490349      1
#> 3  s21    3 0.45471396      1
#> 4  s12    4 0.37668428      1
#> 5  s27    5 0.19122016      1
#> 6  s14    6 0.17695848      1
#> 7  s30    7 0.14896329      1
#> 8  s18    8 0.08848766      1
```

The cumulative loss divided by the number of species gives the proportion of
total coverage achieved by the top $k$ sites. Here, five sites reach 80% and
ten reach 92%, after which returns diminish quickly:

```r
coverage = cumsum(ranked$loss) / ncol(example_species)
round(coverage[c(1, 3, 5, 10, 15, 20)], 2)
#> [1] 0.41 0.69 0.80 0.92 0.96 0.99
```

Because each species counts equally regardless of how common it is, sites of
rare species are kept early. In this example, every species is well represented
by $k = 5$, including both sites of the rare species.

```r
held = example_species[ranked$site, ] > 0
rbind(top3 = colSums(held[1:3, ]), top5 = colSums(held[1:5, ]), top10 = colSums(held[1:10, ]))
#>       common_a common_b mid_a mid_b rare
#> top3         3        3     3     2    1
#> top5         4        5     4     3    2
#> top10        9        9     8     5    2
```
