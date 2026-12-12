# Regulator lists

The regulator lists distributed with PISCES: HGNC gene symbols, one per line. The source they were compiled from is not recorded in this repository. PISCES builds one ARACNe3 network per list and network group.

| File | Class | Lines | Unique genes |
|---|---|---|---|
| `human_hugo/tfs-hugo.txt` | transcription factors | 1,785 | 1,784 |
| `human_hugo/cotfs-hugo.txt` | transcriptional co-factors | 668 | 668 |
| `human_hugo/sig-hugo.txt` | signalling proteins | 3,455 | 3,452 |
| `human_hugo/surface-hugo.txt` | surface proteins | 3,620 | 3,570 |

Some files contain duplicate lines: `tfs-hugo.txt` has 1 extra line (one gene listed twice), `sig-hugo.txt` 3 (three genes listed twice) and `surface-hugo.txt` 50 (11 genes listed more than once, mostly KIR genes). The files are kept as distributed; count unique genes with `sort -u <file> | wc -l`.

7,742 unique genes in total. A gene in more than one list gets one activity score, combined over the networks that contain it (metaVIPER).
