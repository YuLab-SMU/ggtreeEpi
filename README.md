# ggtreeEpi

`ggtreeEpi` adds epidemiological annotation layers to the `ggtree` grammar of
graphics. All plotting functions return layers that are added to a plot with
`+`; generic primitives live in `ggtree`, and time-stamped tree data input and
output lives in `treeio`.

## Example

```r
library(ggtree)
library(treeio)
library(ggtreeEpi)

file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
                    package = "treeio")
tr <- read.nextstrain.json(file, branch.length = "num_date")
mrsd <- treelayout::decimal2Date(max(tr@data$num_date))

p <- ggtree(tr, mrsd = mrsd, as.Date = TRUE) +
     geom_tippoint(aes(color = region))

q <- p + facet_clade_freq(clade = "region", binwidth = "year") +
         facet_sampling(binwidth = "year")

set.seed(1)
dates <- seq(as.Date("2012-01-01"), as.Date("2016-09-01"), by = "month")
rt <- data.frame(date = dates, mean = runif(length(dates), 0.6, 1.8))
rt$lower <- rt$mean - 0.25
rt$upper <- rt$mean + 0.25

q + facet_timeseries(rt,
    mapping = aes(x = date, y = mean, ymin = lower, ymax = upper),
    panel = "Rt")
```

![demo](figures/demo.png)

## Other layers

```r
# discrete state transitions along branches
p + geom_migration("region", geom = "curve", label = TRUE)

# mutation labels from Nextstrain branch_attrs
p + geom_mutation()

# map inset and tip links; the map can sit at a node, at a panel position,
# or beside the tree (reserve = "right")
p2 + inset_map(map, position = "right", reserve = "right",
               width = 0.4, height = 0.3) +
     geom_tip_link()

# TreeTime mugration output
mug <- read.treetime.mugration(dir)
```

- `facet_clade_freq()`, `facet_sampling()` and `facet_timeseries()` add
  annotation panels sharing the tree x axis.
- `geom_migration()` draws discrete state transitions along branches and
  needs the state on internal nodes (e.g. from ancestral state reconstruction
  or a Nextstrain JSON tree). It supports the rectangular layout.
- `geom_mutation()` draws mutation labels at branch midpoints from the
  `branch_attrs` column produced by `read.nextstrain.json()`.
- `facet_mutation_freq()` and `facet_entropy()` plot allele frequencies and
  site entropy over time in panels sharing the tree x axis; they use
  `treeio::mutation_states()` to reconstruct tip alleles from `branch_attrs`.
- `facet_coverage()` plots the proportion of sampled tips relative to external
  case counts over time; `facet_timeseries()` accepts case counts, Rt, growth
  rate and skyline/effective population size data provided as data frames.
- `migration_summary()` counts directed transitions between states and
  `geom_migration_matrix()` plots the result as a tile layer;
  `geom_migration_chord()` and `geom_migration_flowmap()` draw chord diagrams
  and weighted flow maps; `geom_migration()` and `geom_mutation()` also
  support circular, fan and inward circular layouts.
- `facet_epi_curve()` aligns a case-count epidemic curve with the tree and
  counts line-list rows when `y` is not mapped; `facet_importation()` counts
  state transitions into a region per time bin.
- `snp_clusters()` assigns SNP-distance clusters and `geom_cluster()`
  highlights their MRCA clades.
- `geom_hpd()` adds `sf` HPD polygons from continuous phylogeography to a map,
  and `transmission_tree()` turns case/infector/time data into a transmission
  tree that can be plotted with `ggtree`.
- `inset_map()` places a geographic map (`sf`, a coordinate data frame or a
  ggplot) at a tree node, at a panel position, or beside the tree using
  `reserve = "left"/"right"`. It records the inset geometry on the plot, so
  `geom_tip_link()` can draw segments from tips to their map locations. Tip
  coordinates must be in the same coordinate system as the map.
- `read.treetime.mugration()` reads TreeTime mugration output into a `treedata`
  object with node states and `prob_<state>` columns.

See the vignette for a quick start and the
[book chapter](https://yulab-smu.top/treedata-book-2ed/14c_ggtreeEpi.html#sec-ggtreeEpi)
for the full documentation.
