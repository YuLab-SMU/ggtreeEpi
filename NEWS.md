# ggtreeEpi 0.0.1.002

+ `geom_tip_link()` connects tree tips to their locations on a recorded `inset_map()` inset; `inset_map()` now records its geometry on the plot and gains explicit `hjust`, `vjust`, `x`, `reverse_x` and `reverse_y` arguments (2026-12-20, Sun)
+ `inset_map()` adds a geographic map inset (sf, coordinate data frame or ggplot) at a tree node (2026-12-20, Sun)
+ `facet_clade_freq()` plots clade proportions over time in a panel sharing the x axis with a time-scaled tree (2026-12-20, Sun)
+ `facet_sampling()` plots sampled tips per time bin, aligned with the tree x axis (2026-12-20, Sun)
+ `geom_migration()` draws discrete state transitions along branches from ancestral states stored on internal nodes (2026-12-20, Sun)
