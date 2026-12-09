# Programs for the remarks of main.tex

Pure Python 3 (standard library, exact rational arithmetic). Run from this directory.

| Program | Remark | Output | Run time (1 CPU) |
|---|---|---|---|
| `polya_currents.py [NMAX]` | Remark following the Pólya-current lemma | `../data/polya_currents.txt` (NMAX = 14) | ~7 s |
| `check_wall_comparison.py` | Remark following the folded (outer-domain) comparison lemma | `../data/wall_comparison.txt` | ~1.5 s |
| `check_box.py` | Remark on the contact identity and the flow bound | `../data/exact_box.txt` | <1 s |
| `check_spike.py` (imports `check_box.py`) | Remark on the spike constants Gamma | `../data/spike_residues.txt` | <1 s |

```bash
python3 polya_currents.py 14 > ../data/polya_currents.txt
python3 check_wall_comparison.py > ../data/wall_comparison.txt
python3 check_box.py > ../data/exact_box.txt
python3 check_spike.py > ../data/spike_residues.txt
```

`check_wall_comparison.py` is the research program with one change: `mask.bit_count()`
(Python >= 3.10) is replaced by `bin(mask).count("1")`, so that it runs under Python 3.8.
All four outputs were regenerated for this paper; the three research outputs are
byte-identical to the originals.
