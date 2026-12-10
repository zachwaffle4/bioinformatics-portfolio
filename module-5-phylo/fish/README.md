# Retrovirus (RV) Sequences in Fish

Building distance-based and maximum-likelihood trees in R from an alignment of retrovirus protein sequences found in fish genomes, then checking how well supported the result is. All code is in [`fish.Rmd`](fish.Rmd). The knitted report with every output is `fish.html`.

## Files

| File | Contents |
|---|---|
| `fish_align.fasta` | input alignment: 20 amino acid sequences, 418 positions each |
| `fish.Rmd` / `fish.html` | analysis script and knitted report |
| `fish_alignment.png` | alignment plot (`ape::image`), colored by amino acid class |
| `fish_tree.png` | final ML tree with bootstrap support (ggtree) |

## Data

One RV sequence from each of 20 fish species, labeled by abbreviated species name (`N_furz`, `X_macu`, `T_rubr`, ...). The species include killifish and pupfish, livebearers (platyfish, molly, guppy), mudskippers and other gobies, pufferfish, stickleback, rockfish, sea bass, barramundi, large yellow croaker and tuna.

![Alignment of the 20 fish RV sequences](fish_alignment.png)

## Analyses

Packages: `ape`, `phangorn`, `seqinr`, `ggtree`, `ggplot2`.

1. **Explore the alignment:** read with `read.FASTA(type = "AA")`, check sequence count and length, plot it with `image()`.
2. **Distance matrix:** `dist.ml()` on the alignment converted to `phyDat`.
3. **Neighbor-joining tree:** `NJ()`, plotted unrooted and then midpoint-rooted (`midpoint()`), since the alignment has no outgroup.
4. **Maximum likelihood:** started from the NJ tree with `pml()`, optimized with `optim.pml()` under three protein models and compared by AIC:

   | Model | AIC |
   |---|---|
   | **JTT** | **13005.51** |
   | WAG | 13098.64 |
   | LG | 13215.01 |

   JTT fit best, so it was used for the rest of the analysis.
5. **NJ vs ML:** both trees plotted side by side.
6. **Bootstrapping:** 100 replicates with `bootstrap.pml()`, with support mapped onto the ML tree using `plotBS()`.
7. **Final figure:** midpoint-rooted ggtree plot with tip labels, bootstrap values and a scale bar.

![Maximum-likelihood tree with bootstrap support](fish_tree.png)

## Outcome and significance

The tree is very well supported: all 19 nodes have bootstrap support of at least 0.70, and the lowest is 0.83. With 418 aligned positions there is much more signal here than in the cytochrome c exercise.

Because the virus tree largely follows the host tree, these retroviral sequences most likely entered fish genomes long ago and were passed down with their hosts, rather than jumping between species recently. Places where the virus tree and the host species tree disagree would point to cross-species transmission. 
