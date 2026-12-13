#!/bin/bash
# soibeanHarvest: build a soibean taxon database (tree with ancestral sequences + graph + giraffe indexes)
# from an already rotated and aligned MSA, for vgan built against vg v1.75/1.76.
#
# Steps: clean headers/bases -> RAxML best tree (HKY85) -> IQ-TREE ancestral reconstruction on that tree
#        -> MSA + ancestral sequences realigned with MAFFT -> vg construct -M -> indexes, plus
#        tree_dir/<prefix>.new.dnd and the <prefix> line in soibean_db.baseFreq.
# Changes vs the vg v1.44 version: input is an aligned MSA (rotation/alignment are done upstream; pass
# --unaligned to run the old rotate + MAFFT steps), helper scripts are found next to this script, the old
# `vg gbwt -g/-G`, `vg minimizer -g/-i` and ODGI `vg convert -o` calls are replaced, a .giraffe.gbz is built,
# base frequencies keep full precision and REPLACE an existing entry instead of appending a duplicate, and the
# tree's node names are checked against the graph's path names.
set -euo pipefail

usage() {
    cat <<EOF
Usage: $0 <MSA_FASTA> <prefix> [options]
  MSA_FASTA          rotated + aligned MSA (e.g. mito_db/data/Ursidae/Ursidae_all2.realigned.fa)
  prefix             taxon name, used as --dbprefix for soibean
Options:
  -o, --out-dir DIR  soibean directory to write into (default: .); gets <prefix>.{vg,og,gbwt,giraffe.gbz,dist,min},
                     tree_dir/<prefix>.new.dnd, soibean_db.baseFreq and soibean_db.clade (copied from vgan if missing)
  -t, --threads N    threads for RAxML/IQ-TREE/vg (default: 8)
  --unaligned        input is raw FASTA: rotate (rotate_by_substring.py) and align with MAFFT first
  --substring STR    rotation anchor for --unaligned (default: longest common substring)
  --keep-work        keep intermediate files in <out-dir>/<prefix>_work/
EOF
}

TOOLS_DIR=$(readlink -f "$(dirname "$0")")
VGAN_SOIBEAN_DIR="$TOOLS_DIR/../share/vgan/soibean_dir"
OUT=.; THREADS=8; UNALIGNED=0; SUBSTRING=""; KEEP=0; POS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        -o|--out-dir) OUT="$2"; shift 2 ;;
        -t|--threads) THREADS="$2"; shift 2 ;;
        --unaligned) UNALIGNED=1; shift ;;
        --substring) SUBSTRING="$2"; shift 2 ;;
        --keep-work) KEEP=1; shift ;;
        -*) echo "Unknown option $1" >&2; usage; exit 1 ;;
        *) POS+=("$1"); shift ;;
    esac
done
[[ ${#POS[@]} -eq 2 ]] || { usage; exit 1; }
IN=$(readlink -f "${POS[0]}"); prefix="${POS[1]}"
[[ -s "$IN" ]] || { echo "Error: '$IN' not found or empty." >&2; exit 1; }
[[ "$prefix" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo "Error: prefix must be [A-Za-z0-9_.-]." >&2; exit 1; }

IQTREE=$(command -v iqtree2 || command -v iqtree || true)
for tool in raxmlHPC-PTHREADS vg python mafft; do
    command -v "$tool" > /dev/null || { echo "Error: '$tool' not found in PATH." >&2; exit 1; }
done
[[ -n "$IQTREE" ]] || { echo "Error: iqtree2/iqtree not found in PATH." >&2; exit 1; }
VGV=$(vg version 2>/dev/null | grep -o 'v[0-9]\+\.[0-9]\+\.[0-9]\+' | head -1 || true)
[[ "$VGV" == v1.76.* ]] || echo "Warning: vg $VGV; vgan's index formats were verified with vg v1.76.x." >&2

mkdir -p "$OUT/tree_dir"; OUT=$(readlink -f "$OUT")
W="$OUT/${prefix}_work"; rm -rf "$W"; mkdir -p "$W"; cd "$W"
echo "[$prefix] working in $W"

# 1. clean: bases outside ACGTN- -> N, uppercase; header -> first word-safe name ([A-Za-z0-9_.] only)
awk '/^>/{ h=substr($0,2); gsub(/ /,"_",h); gsub(/[^A-Za-z0-9_.]/,"",h); print ">" h; next }
     { s=toupper($0); gsub(/[^ACGTN-]/,"N",s); print s }' "$IN" > clean.fa
dups=$(grep '^>' clean.fa | sort | uniq -d | head -3)
[[ -z "$dups" ]] || { echo "Error: duplicate sequence names after cleaning: $dups" >&2; exit 1; }
nseq=$(grep -c '^>' clean.fa); [[ $nseq -ge 4 ]] || { echo "Error: need >= 4 sequences for a tree, got $nseq." >&2; exit 1; }

if [[ $UNALIGNED -eq 1 ]]; then
    if [[ -n "$SUBSTRING" ]]; then python "$TOOLS_DIR/rotate_by_substring.py" clean.fa "$prefix" --substring "$SUBSTRING"
    else python "$TOOLS_DIR/rotate_by_substring.py" clean.fa "$prefix"; fi
    mafft --auto --thread "$THREADS" "${prefix}_rotated.fa" | awk '/^>/{print;next}{print toupper($0)}' > msa.fa
else
    cp clean.fa msa.fa
fi
awk '/^>/{next}{n+=length($0)} END{exit n==0}' msa.fa

# 2. base frequencies over the MSA (as before: A,C,G,T counts / total)
read -r fA fC fG fT < <(awk '/^>/{next}{a+=gsub(/A/,"");c+=gsub(/C/,"");g+=gsub(/G/,"");t+=gsub(/T/,"")}
    END{s=a+c+g+t; if(s==0) exit 1; printf "%.20f %.20f %.20f %.20f\n", a/s, c/s, g/s, t/s}' msa.fa)

# 3. tree + ancestral states
nice -n 19 raxmlHPC-PTHREADS -s msa.fa -m GTRCATX --HKY85 -n "$prefix" -p 76 -T "$THREADS" -d -w "$W" > raxml.log
nice -n 19 "$IQTREE" -s msa.fa -m HKY+G -te "RAxML_bestTree.${prefix}" --prefix "${prefix}.anc" -asr -nt "$THREADS" -redo > iqtree.log
python "$TOOLS_DIR/extractAncSeq.py" "${prefix}.anc.state" "${prefix}.anc.fa"
awk 'BEGIN{FS=""} /^>/{print;next} {for(i=1;i<=NF;i++) printf (($i ~ /[ACGTacgt]/) ? toupper($i) : "N"); printf "\n"}' \
    "${prefix}.anc.fa" > anc.clean.fa

# 4. MSA + ancestors (ancestral sequences are alignment-length with gaps as N: realign everything)
cat msa.fa anc.clean.fa | mafft --thread "$THREADS" /dev/stdin 2> mafft.log | awk '/^>/{print;next}{print toupper($0)}' > all.fa
sed 's/^>Node\([0-9]\+\)$/>N\1'"${prefix}"'/' all.fa > renamed.fa
sed 's/Node\([0-9]\+\)/N\1'"${prefix}"'/g' "${prefix}.anc.treefile" > "$OUT/tree_dir/${prefix}.new.dnd"

# 5. graph + indexes (built from the graph's embedded paths; .og and .giraffe.gbz share node IDs)
P="$OUT/$prefix"
rm -f "$P".shortread.*
vg construct -M renamed.fa > pre.vg
vg mod -X 5 pre.vg > "$P.vg"
vg convert -a "$P.vg" > "$P.og"
vg gbwt -x "$P.og" -E -o "$P.gbwt"
vg gbwt -x "$P.og" -E --gbz-format -g "$P.giraffe.gbz"
vg index -t "$THREADS" -j "$P.dist" "$P.giraffe.gbz"
# Default -M is <prefix>.min (k20/w10). giraffe rebuilds its zipcode index at run time with the k/w read from the
# header of the -M file, so the three variants select their own sensitivity: -M <prefix>.sen (k10/w3, sensitive),
# -M <prefix>.rec (k17/w8), -M <prefix>.con (k20/w10, conservative = default).
vg minimizer -t "$THREADS" -k 20 -w 10 -d "$P.dist" -o "$P.min" "$P.giraffe.gbz"
for kw in sen:10:3 rec:17:8 con:20:10; do
    IFS=: read -r n k w <<< "$kw"
    vg minimizer -t "$THREADS" -k "$k" -w "$w" -d "$P.dist" -o "$P.$n.min" "$P.giraffe.gbz"
done

# 6. checks: every tree node (tips + N<i><prefix>) is exactly one graph path and vice versa
python - "$OUT/tree_dir/${prefix}.new.dnd" <(vg paths -L -x "$P.og") <<'EOF'
import re, sys
tree = open(sys.argv[1]).read()
names = set(re.findall(r'[(,)]\s*([A-Za-z0-9_.]+)\s*(?=[:,);])', tree))
paths = set(l.strip() for l in open(sys.argv[2]) if l.strip())
if names != paths:
    print("Error: tree nodes and graph paths differ:\n  only in tree:", sorted(names - paths)[:5],
          "\n  only in graph:", sorted(paths - names)[:5], file=sys.stderr); sys.exit(1)
print(f"Checks: {len(names)} tree nodes == {len(paths)} graph paths")
EOF
[[ "$(vg stats -r "$P.og" | cut -f2)" == "$(vg stats -r "$P.giraffe.gbz" | cut -f2)" ]] \
    || { echo "Error: .og and .giraffe.gbz node IDs differ." >&2; exit 1; }

# 7. soibean side files: baseFreq entry (replace, not append) and a clade file soibean insists on
BF="$OUT/soibean_db.baseFreq"
[[ -f "$BF" ]] || cp "$VGAN_SOIBEAN_DIR/soibean_db.baseFreq" "$BF"
[[ -f "$OUT/soibean_db.clade" ]] || cp "$VGAN_SOIBEAN_DIR/soibean_db.clade" "$OUT/soibean_db.clade"
awk -v p="$prefix" '$1!=p' "$BF" > "$BF.tmp"
echo "$prefix $fA $fC $fG $fT" >> "$BF.tmp"; mv "$BF.tmp" "$BF"

cd "$OUT"; [[ $KEEP -eq 1 ]] || rm -rf "$W"
echo "[$prefix] done: $P.{vg,og,gbwt,giraffe.gbz,dist,min,sen.min,rec.min,con.min}, tree_dir/${prefix}.new.dnd, soibean_db.baseFreq"
echo "Run: vgan soibean --soibean_dir $OUT/ --tree_dir $OUT/tree_dir/ --dbprefix $prefix ..."
