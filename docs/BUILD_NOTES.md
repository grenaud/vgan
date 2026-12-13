# Build notes: where the dependencies come from and how they were checked

The README ("Building vgan from source") says how to build. This file records what the build rests on, so that a later change (a new vg, a new rpvg) can be compared with what was tested. The tests were run in November 2026 on Ubuntu 24.04 (g++ 13.3, cmake 3.28) in a clean directory, without sudo.

## rpvg

TrailMix calls rpvg inside the vgan process (`rpvg_main()`), and passes the option `--vgan-temp-dir`. Upstream `jonassibbesen/rpvg` has neither. `build_deps.sh` uses the tag `vgan-1` of `github.com/grenaud/rpvg`, which is upstream commit `46ba0bb` (2022-11-09) plus the changes below.

* `src/rpvg_main.hpp` holds the whole original `main()` as `int rpvg_main(int argc, char* argv[])`; `main()` only calls it. `rpvg_main()` is not in `lib/librpvg.a` (10 objects); vgan's `run_trailmix.cpp` includes the header, so the function is compiled into vgan.
* `--vgan-temp-dir` is required (rpvg throws if it is missing; vgan always passes it) and its value is never used.
* The option set is otherwise the same as upstream's, but some options do nothing in this version:

| change | effect |
|---|---|
| `alignment_path_finder.cpp`: the call of `filterAlignmentSearchPaths` is replaced by `if (false)` (2 places) | `--filt-best-score` has no effect |
| `rpvg_main.hpp`: `path_clusters.addNodeClusters(...)` is commented out | `--path-node-cluster` has no effect |
| `rpvg_main.hpp`: `collapse_haps = false` | matters only for `-i transcripts` with `--path-info`; vgan uses `haplotypes` and `haplotype-transcripts` |
| `read_path_probabilities.cpp`: `quickMergeIdentical` returns false at once, the sort of `read_path_cluster_probs` is commented out | identical read-path rows are not merged; equivalent in principle, tiny probabilities can differ |
| `alignment_path_finder.cpp`: `mergeAlignmentSearchPath(...)` commented out (2 places) | merging of paired-end paths differs from upstream; not exercised by single-end input |
| OpenMP: serial cluster assignment, `critical` around `estimate()`, one writer thread for joint haplotypes | speed only |

None of the later upstream changes (2023 to 2025, for example the fix of an infinite loop in the fragment estimation) are in this version.

**Check against the original build.** Sample `T2a1_mix_5_c4`, public database, `-k 2 --chains 5 --iter 100000 --depth 10 -t 4`: the original server build, a clean build with the server's rpvg, and a clean build with a reconstruction of rpvg on upstream HEAD gave the same sources (Node20 and homo_heidel), the same mixture proportions (0.911 and 0.089) and R-hat values between 1.0001 and 1.004. One sample does not prove numerical equality. RPVG's own haplotype list differed in a secondary pair of probability 0.0007 in one run; the reason was not found.

## SAFARI (the mapper TrailMix runs as a subprocess)

`build_deps.sh` downloads the release asset `v1.0.1` of `grenaud/SAFARI` (static, 792,845,072 bytes, `vg version 79cc189`). The binary used on the original server was `v1.0.0-6-g667d8f7` (dynamic). Both map six test samples (33,551 reads) in the same way: the alignments (score, mapping quality, identity, nodes, edits) are identical for 33,550 reads. The one difference is an extremely damaged read at the limit of alignment. The `v1.0.0` and `v1.0.1` assets have the same size; the `v1.0.1` asset probably is the `v1.0.0` binary, and the git tag `v1.0.1` (`6d07729`) is a later commit whose mapper source differs by 163 lines. A SAFARI built from that tag was not tested.

## vg

vg is pinned to commit `6193310e3` (v1.75.0-258). Only `lib/libvg.a` and seven subcommand objects are built, not `bin/vg`.

## Clean build on a machine without sudo

| step | result |
|---|---|
| system packages | missing on the test machine: `meson ninja-build libdw-dev libelf-dev nasm`. `apt-get download` and `dpkg -x` into a prefix works for the `-dev` packages. meson and ninja come from `python3 -m pip install --prefix $PREFIX meson ninja` (`python3 -m venv` fails without `python3-venv`). vg needs both, to build cairo and pixman. |
| clone of the vg submodules | `deps/cairo` and `deps/pixman` use `git://anongit.freedesktop.org`, which hangs behind many firewalls. `build_deps.sh` clones them over https from gitlab.freedesktop.org (278 s). |
| `lib/libgab/gzstream/version` | has to be renamed (done by `build_deps.sh`): with `-std=c++2a` it shadows the C++ header `<version>` and the build stops with `invalid digit "8" in octal constant`. |
| vg | `libvg.a` in 265 s and the subcommand objects in 61 s (6 jobs, `nice`) |
| rpvg | 11 objects in 11 s |
| vgan | 24 s |
| the marker files `src/vgmade` etc. | harmless; they are tracked in git |

## Not tested

`sudo make -C vg_newest get-deps`, `--library-type`, `--is-ancient`, paired-end input, and a paired-end comparison of this rpvg with upstream (the pair-merge calls are commented out here).
