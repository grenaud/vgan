[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?styl=flat)](http://bioconda.github.io/recipes/vgan/README.html)
# vgan

vgan is a suite of tools for pangenomics. We currently support three main subcommands: Haplocart (for modern human mtDNA haplogroup classification), euka (for bilaterian abundance estimation of ancient environmental DNA) and soibean (for species identification and multiple source estimation of filtered bilateria data from ancient environmental DNA). The underlying data structure is the VG graph (see https://github.com/vgteam/vg).

You can find the complete **installation guide** and detailed **manuals** for each subcommand in our [**wiki**](https://github.com/grenaud/vgan/wiki).

**vgan is supported for use on Linux systems.**

## Release build (recommended)

The easiest way to run vgan is to download the static binary. 

**Step 1**: Download the static binary.

The list of releases is here: https://github.com/grenaud/vgan/tags. Each release comes with a static binary. Find the URL of the static binary by right-clicking and selecting "copy link"

```
wget [URL TO RELEASE BINARY]
```

Where you paste the URL of the binary, copy the executable in a bin/ directory in your home directory:

```
mkdir -p $HOME/bin/
cp vgan $HOME/bin/
```

**Step 2**: Mark the binary executable:

```
chmod +x $HOME/bin/vgan
```
**Step 3**: Create the vgan folder structure:
```
mkdir -p $HOME/share/vgan/euka_dir/
mkdir -p $HOME/share/vgan/hcfiles/
mkdir -p $HOME/share/vgan/soibean_dir/
mkdir -p $HOME/share/vgan/damageProfiles/
mkdir -p $HOME/share/vgan/plottingScripts/
```
Once the folder structure is created, we can download the necessary files. 
Find download instructions as well as detailed manuals for **euka**, **HaploCart**, and **soibean** in our [**wiki**](https://github.com/grenaud/vgan/wiki). 

## keelime usage

keelime builds a hybrid / reference-guided consensus for a taxon identified by euka/soibean, using that taxon's pangenome graph and the mapped reads.

```
vgan keelime -fq1 [input.fq.gz] --dbprefix [taxon name] -o [output prefix] -p [path name] --mode normal
vgan keelime -fq1 [input.fq.gz] --dbprefix [taxon name] -o [output prefix] -p [path name] --mode normal --deam5p ../share/damageProfiles/dhigh5.prof --deam3p ../share/damageProfiles/dhigh3.prof
```

```
Options:
  --keelime_dir <directory>   Directory containing the keelime graph files (<dbprefix>.og/.gbwt/.giraffe.gbz/.dist/.min)
  --dbprefix <prefix>         Prefix for the database files
  --clade <file>              Clade file listing the taxon node ranges (default: <keelime_dir>/keelime_db.clade)
  -o [STR]                    Output file prefix (default: keeOut)
  -fq1 <filename>             Input FASTQ file (single-end or first pair)
  -fq2 <filename>             Input FASTQ file (second pair)
  -i                          Interleaved paired-end input in -fq1
  -g <filename>               Input GAM file (SAFARI output)
  -M [STR]                    Alternative minimizer prefix input
  -t <threads>                Number of threads (default: 1)
  -z <directory>              Temporary directory for intermediate files (default: /tmp/)
  -p [STR]                    Name of the reference path
  --verbose                   Per-position and per-contig diagnostics on stderr

Assembly parameters:
  --mode [STR]                normal: positions with contradicting base counts are resolved by a 65% majority rule (failing positions are masked) (default).
                              reckless: positions with contradicting base counts are resolved by majority rule (ties are masked).
                              strict: positions with contradicting base counts are resolved by a 90% majority rule (failing positions are masked).
  -c  [INT]                   Minimum number of bases covering a position in the consensus (default: 1)
  --call-from [STR]           counts: call each position from the base counts (default).
                              posterior: call the most probable state if its posterior (all reads combined, flat prior)
                              passes the --mode threshold (normal 0.65, strict 0.9, reckless unique maximum), else N.
                              The posterior assumes one true base per position and is overconfident at mixed sites.
  -mL [INT]                   Minimum overlap length between reads and in the final contig merge (default: 10)
  -mS [INT]                   Minimum overlap score between reads and between contigs (default: 15)
  -uR [true|false]            Unknown reference: no N bridges over uncovered bases / unknown node IDs; contigs separated by a single N (default: false)
  -uC [true|false]            Also add contigs without a node on the reference path to the consensus (default: false)
  -mM [true|false]            Experimental: also join reads sharing a graph depth (default: false)

Damage options:
  --deam5p [.prof]            5p deamination profile (default: no damage)
  --deam3p [.prof]            3p deamination profile (default: no damage)

Outputs (PREFIX = -o):
  PREFIXContig.fa.gz           Assembled contigs
  PREFIXConsensus.fa.gz        Consensus on the -p reference path (deletion columns removed)
  PREFIXCountMatrix.tsv        Base counts (A,C,G,T,-) per consensus position
  PREFIXProbabilityMatrix.tsv  Posterior of A,C,G,T,- per consensus position from all covering reads (NA = no data)
```

# Support:

vgan is actively supported and maintained.
If you discover an issue with the program, please submit a bug report on GitHub or send an email. 

Contact:<br>

  Haplocart: jdru@dtu.dk or gabriel.reno@gmail.com 
  euka: n.alexandra.vogel@gmail.com or gabriel.reno@gmail.com
  soibean: n.alexandra.vogel@gmail.com or gabriel.reno@gmail.com
<br>
