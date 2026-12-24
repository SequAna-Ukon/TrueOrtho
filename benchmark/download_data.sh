#!/usr/bin/env bash
# Downloads the public data used for the benchmark and the close-species analysis into the current directory.
set -euo pipefail

mkdir -p reference proteomes baselines

# 1. QfO reference trees (SwissTree, dataset version 2022.1) and ID mapping (Zenodo record 10517603)
for f in ReconciledTrees_SwissTrees.drw mapping.json.gz swissprot.txt.gz; do
  wget -nc -O "reference/$f" "https://zenodo.org/records/10517603/files/$f?download=1"
done

# 2. QfO 2022_02 reference proteomes; only the ten proteomes used here are extracted (canonical sequences)
BASE=https://ftp.ebi.ac.uk/pub/databases/reference_proteomes/previous_releases/qfo_release-2022_02
wget -nc -P proteomes "$BASE/QfO_release_2022_02.tar.gz"
( cd proteomes && tar -xzf QfO_release_2022_02.tar.gz --wildcards \
    '*UP000005640_9606.fasta' '*UP000000589_10090.fasta' '*UP000000803_7227.fasta' \
    '*UP000001940_6239.fasta' '*UP000002311_559292.fasta' '*UP000006548_3702.fasta' \
    '*UP000001450_36329.fasta' '*UP000001449_35128.fasta' '*UP000005238_164328.fasta' '*UP000006906_3055.fasta' )

# 3. Public QfO 2022 predictions used as baselines
wget -nc -O baselines/OrthoFinder.txt "https://b2share.eudat.eu/records/d8nrr-9fs80/files/OrthoFinder.txt?download=1"
wget -nc -O baselines/OMA.2.5.0-VPairs.txt.gz "https://b2share.eudat.eu/records/w3r7b-da890/files/OMA.2.5.0-VPairs.txt.gz?download=1"

echo "Done. Proteomes are in proteomes/Eukaryota/."
