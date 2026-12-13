#!/bin/bash
# Build the per-taxon soibean graph + giraffe indexes from soibean_db.og, for vgan built against vg v1.75/1.76
# (vgan is pinned to vg 6193310e3; vg v1.76.0/v1.76.1 use the same libbdsg/gbwt/gbwtgraph, i.e. identical
# .dist/.gbz/.gbwt/.min/HashGraph formats). Install e.g. with:  mamba create -p <env> -c conda-forge -c bioconda vg=1.76.1
#
# Old version (vg v1.44) notes: `vg gbwt -g X.gg -G X.gfa` changed meaning, `vg convert -o` wrote ODGI (no longer
# readable), and no .giraffe.gbz was built although vgan maps with `-Z <taxon>.giraffe.gbz`.
set -euo pipefail

show_help() {
    cat <<EOF
Usage: $0 <taxon_name> [options]
       $0 taxa [options]            list the taxa available in soibean_db.clade

Options:
  --vg-path <path>     vg executable or directory containing it (default: vg on PATH)
  --db-dir <dir>       directory with soibean_db.og and soibean_db.clade (default: this script's directory)
  --out-dir <dir>      where to write <taxon>.* (default: --db-dir)
  -t, --threads <n>    threads for indexing (default: 4)
  -f, --force          overwrite existing <taxon>.* files
  -h, --help           show this help

Writes <taxon>.vg, <taxon>.og (HashGraph), <taxon>.gbwt, <taxon>.giraffe.gbz, <taxon>.dist, <taxon>.min (k=20, w=10).
Example: $0 Ursidae --vg-path /path/to/env/bin -t 8
EOF
}

SCRIPT_DIR=$(readlink -f "$(dirname "$0")")
VG=""; DB_DIR="$SCRIPT_DIR"; OUT_DIR=""; THREADS=4; FORCE=0; TAXON=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help) show_help; exit 0 ;;
        --vg-path) VG="${2:?--vg-path needs a value}"; shift 2 ;;
        --db-dir)  DB_DIR="${2:?--db-dir needs a value}"; shift 2 ;;
        --out-dir) OUT_DIR="${2:?--out-dir needs a value}"; shift 2 ;;
        -t|--threads) THREADS="${2:?--threads needs a value}"; shift 2 ;;
        -f|--force) FORCE=1; shift ;;
        -*) echo "Unknown option: $1" >&2; show_help; exit 1 ;;
        *) if [[ -z "$TAXON" ]]; then TAXON="$1"; shift; else echo "Unexpected argument: $1" >&2; exit 1; fi ;;
    esac
done
[[ -n "$TAXON" ]] || { show_help; exit 1; }
OUT_DIR="${OUT_DIR:-$DB_DIR}"
CLADE_FILE="$DB_DIR/soibean_db.clade"
DB_OG="$DB_DIR/soibean_db.og"

if [[ ! -f "$CLADE_FILE" ]]; then
    echo "soibean_db.clade not found in $DB_DIR. Downloading..."
    wget -O "$CLADE_FILE" https://raw.githubusercontent.com/grenaud/vgan/main/share/vgan/soibean_dir/soibean_db.clade \
        || { rm -f "$CLADE_FILE"; echo "Error: could not download $CLADE_FILE." >&2; exit 1; }
fi

if [[ "$TAXON" == "taxa" ]]; then
    awk '{print $2}' "$CLADE_FILE"
    exit 0
fi

# --- vg executable ---------------------------------------------------------------
if [[ -n "$VG" && -d "$VG" ]]; then VG="$VG/vg"; fi
if [[ -z "$VG" ]]; then VG=$(command -v vg || true); fi
[[ -n "$VG" && -x "$VG" ]] || { echo "Error: no vg executable found (use --vg-path; needs vg v1.76.x, e.g. bioconda vg=1.76.1)." >&2; exit 1; }
VG_VERSION=$("$VG" version 2>/dev/null | grep -o 'v[0-9]\+\.[0-9]\+\.[0-9]\+' | head -1 || true)
echo "Using $VG ($VG_VERSION)"
case "$VG_VERSION" in
    v1.76.*) ;;
    *) echo "Warning: vgan's index formats were verified with vg v1.76.x (same libraries as vgan's pinned vg); $VG_VERSION may write incompatible .dist/.gbz files." >&2 ;;
esac

# --- taxon node range (exact match on the name column) -----------------------------
read -r START END < <(awk -v t="$TAXON" '$2==t{print $5, $6; exit}' "$CLADE_FILE") || true
if ! [[ "${START:-}" =~ ^[0-9]+$ && "${END:-}" =~ ^[0-9]+$ ]]; then
    echo "Error: taxon '$TAXON' not found in $CLADE_FILE (list them with: $0 taxa)." >&2; exit 1
fi
echo "Taxon $TAXON: soibean_db node range $START:$END"

[[ -f "$DB_OG" ]] || { echo "Error: $DB_OG not found." >&2; exit 1; }
if ! "$VG" stats -N "$DB_OG" > /dev/null 2>&1; then
    echo "Error: vg cannot read $DB_OG. If it is the old ODGI-format file, convert it once with an old vg (e.g. v1.44):" >&2
    echo "       vg convert -a soibean_db.og > soibean_db.hg && mv soibean_db.hg soibean_db.og" >&2
    exit 1
fi

mkdir -p "$OUT_DIR"
P="$OUT_DIR/$TAXON"
if [[ $FORCE -eq 0 ]] && ls "$P".{vg,og,gbwt,giraffe.gbz,dist,min} > /dev/null 2>&1; then
    echo "Error: $P.* already exist (use --force to overwrite)." >&2; exit 1
fi
rm -f "$P".shortread.* "$P"_pre.vg

# --- subgraph + indexes ------------------------------------------------------------
echo "Extracting subgraph ..."
"$VG" chunk -r "${START}:${END}" -x "$DB_OG" > "${P}_pre.vg"
"$VG" mod -X 5 "${P}_pre.vg" > "$P.vg"
rm -f "${P}_pre.vg"

echo "Building indexes ..."
# Built straight from the graph's embedded paths (not via GFA: path names containing '#' would be rewritten as
# PanSN W-lines). The .og and .giraffe.gbz therefore share node IDs, which soibean relies on.
"$VG" convert -a "$P.vg" > "$P.og"
"$VG" gbwt -x "$P.og" -E -o "$P.gbwt"
"$VG" gbwt -x "$P.og" -E --gbz-format -g "$P.giraffe.gbz"
"$VG" index -t "$THREADS" -j "$P.dist" "$P.giraffe.gbz"
"$VG" minimizer -t "$THREADS" -k 20 -w 10 -d "$P.dist" -o "$P.min" "$P.giraffe.gbz"
chmod +w "$P.dist"

# --- checks ------------------------------------------------------------------------
og_r=$("$VG" stats -r "$P.og" | cut -f2); gbz_r=$("$VG" stats -r "$P.giraffe.gbz" | cut -f2)
og_p=$("$VG" paths -L -x "$P.og" | wc -l); gbz_p=$("$VG" paths -L -x "$P.giraffe.gbz" | wc -l)
expected_p=$(awk -v t="$TAXON" '$2==t{print $4; exit}' "$CLADE_FILE")
echo "Checks: og nodes $og_r / gbz nodes $gbz_r; paths og $og_p / gbz $gbz_p / soibean_db.clade $expected_p"
[[ "$og_r" == "$gbz_r" && "$og_p" == "$gbz_p" ]] || { echo "Error: .og and .giraffe.gbz disagree." >&2; exit 1; }
[[ "$og_p" == "$expected_p" ]] || echo "Warning: path count differs from soibean_db.clade ($expected_p)." >&2

echo "... done! Files: $P.{vg,og,gbwt,giraffe.gbz,dist,min}"
echo "Delete giraffe's cache (${P}.shortread.*) before running soibean with an older vgan; the fixed vgan does it itself."
