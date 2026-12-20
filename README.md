# ggtreeEpi

`ggtreeEpi` adds epidemiological annotation layers to the `ggtree` grammar of
graphics. Generic plotting primitives live in `ggtree`, and reading/writing
time-stamped tree data lives in `treeio`.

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

q <- facet_clade_freq(p, clade = "region", binwidth = "year")
q <- facet_sampling(q, binwidth = "year")
q + geom_migration("region")
```

![demo](figures/demo.png)

- `facet_clade_freq()` and `facet_sampling()` use `facet_plot(align = "x")`
  from `ggtree`, which stacks the annotation panel below the tree and shares
  its x axis.
- `geom_migration()` draws discrete state transitions along branches and
  needs the state on internal nodes (e.g. from ancestral state reconstruction
  or a Nextstrain JSON tree). It supports the rectangular layout.
- `inset_map()` places a geographic map (an `sf` object, a coordinate data
  frame or a ggplot) at a tree node. It records the inset geometry on the
  plot, so `geom_tip_link()` can draw segments from tips to their locations
  on the map:

```r
## tree data (or `data`) needs lon/lat columns for the tips
p <- p %<+% tip_locations
p <- inset_map(p, map, node = root, width = 0.25, height = 0.25)
p + geom_tip_link()
```

  The tip coordinates must be in the same coordinate system as the map.

Next steps include Microreact import/export, TreeTime mugration input and
growth-rate/Rt tracks.
