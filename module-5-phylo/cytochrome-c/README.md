# Cytochrome c Phylogeny

Rebuilding the classic cytochrome c tree: can one short, highly conserved protein recover the evolutionary relationships between mammals, birds, reptiles and yeast? The worksheet with question answers is in [`Cytochrome_c.md`](Cytochrome_c.md).

## Files

| File | Contents |
|---|---|
| `seqdump.txt` | BLAST hits downloaded from NCBI, with full RefSeq headers |
| `cytochrome_c.fasta` | the same 15 sequences with headers shortened to common names |
| `alignments.png` | Clustal Omega alignment (coloured, PHYLIP output) |
| `tree.png` | PhyML tree rendered in FigTree, rooted on yeast, with bootstrap support |
| `Cytochrome_c.md` | worksheet with answers |

## Data

Cytochrome c protein sequences for 15 species. I used human cytochrome c (`NP_061820.1`) as the BLASTp query against the RefSeq Proteins database and picked one hit per species: human, rhesus macaque, dog, horse, donkey, pig, rabbit, kangaroo, rock pigeon, duck, chicken, penguin, sea turtle, tiger rattlesnake and yeast (*S. cerevisiae*). The accession for each species is listed in the worksheet.

## Analyses

1. **Homolog search:** BLASTp of the human sequence, restricted by organism to the target species.
2. **Multiple sequence alignment:** Clustal Omega (protein), exported in PHYLIP format after renaming the headers to common names.
3. **Tree building:** PhyML on the cluster, maximum likelihood under the LG substitution model with 100 bootstrap replicates:
   ```bash
   phyml -i cytochrome_c.phy -d aa -m LG -b 100
   ```
4. **Visualization:** the Newick output (`*_tree.txt`) opened in FigTree, shown as a linear tree rooted on yeast, with a scale bar, bootstrap values on the nodes and common names on the tips.

## Outcome and significance

The alignment shows how strongly cytochrome c is conserved. The vertebrates differ at only 32 of 105 positions, and 54 positions are identical even between yeast and humans. Substitutions are mostly at the ends of the protein.

The tree gets the outgroup and the closest pairs right. Yeast sits at the base, the four birds form a clade (bootstrap 76), and horse + donkey pair up (84). The deeper splits are less reliable:

- The snake lands next to human (43), most likely long-branch attraction.
- The sea turtle branches off before the other vertebrates instead of joining the birds.
- The kangaroo falls inside the placental mammals instead of branching off first.

Support is low overall because cytochrome c is short and has few variable sites. This is the same signal that made it a good 1960s demonstration: it is enough to separate yeast from animals and to group close relatives, but not enough to resolve deep vertebrate relationships.
