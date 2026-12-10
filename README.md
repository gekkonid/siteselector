# `siteselector`: optimal sampling point selection for multispecies environmental analyses

Many analyses in plant ecology and genetics involve associating variation in
something (trait values, allele frequencies, etc) with environmental varaition.
Obviously, our ability to do so is highly dependent on sampling to maximise
statisical power: we would like sites that evenly expore environmental space,
rather than cluster around easy locations, spend excessive effort over large
areas with little environmental variation, or produces sampling patterns that
make certain environmental variables more difficult to disentangle from each
other or from geogrpahic effects.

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
iteratively remove sites that minimises the loss of coverage in decorrelated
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
species below some threshold number of sites. Imporantly, this is a ranking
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
