# Module 5: Phylogenetics

Two exercises that go from protein sequences to a multiple sequence alignment to a phylogenetic tree. Each folder has its own README with the data, methods and results.

| Folder | Data | Tools | Tree method |
|---|---|---|---|
| [`cytochrome-c/`](cytochrome-c/README.md) | cytochrome c from 15 species (human query, yeast outgroup) | BLASTp, Clustal Omega, PhyML, FigTree | Maximum likelihood (LG, 100 bootstraps) |
| [`fish/`](fish/README.md) | retrovirus (RV) protein sequences from 20 fish species | R: ape, phangorn, ggtree | Neighbor-joining and maximum likelihood (JTT, 100 bootstraps) |

## Deliverables

**Cytochrome c exercise**

- [x] Answers to the questions ([`Cytochrome_c.md`](cytochrome-c/Cytochrome_c.md))
- [x] Sequences with full names ([`seqdump.txt`](cytochrome-c/seqdump.txt)) and with shortened names ([`cytochrome_c.fasta`](cytochrome-c/cytochrome_c.fasta))
- [x] Alignment screenshot ([`alignments.png`](cytochrome-c/alignments.png))
- [x] Tree screenshot ([`tree.png`](cytochrome-c/tree.png))
- [x] Write-up ([`cytochrome-c/README.md`](cytochrome-c/README.md))

**Retrovirus sequences in fish exercise**

- [x] Completed R Markdown ([`fish.Rmd`](fish/fish.Rmd), knitted to `fish.html`)
- [x] Alignment PNG ([`fish_alignment.png`](fish/fish_alignment.png))
- [x] Final tree PNG ([`fish_tree.png`](fish/fish_tree.png))
- [x] Write-up ([`fish/README.md`](fish/README.md))
