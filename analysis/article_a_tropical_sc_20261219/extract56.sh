#!/bin/bash
set -euo pipefail
base=https://depot.globalbioticinteractions.org/snapshot/target/data
curl -fsSL "$base/taxa/taxonCache.tsv.gz" | gzip -dc | LC_ALL=C awk -F'\t' '/Sphingidae/' >sphcache
curl -fsSL "$base/tsv/interactions.tsv.gz" | gzip -dc | LC_ALL=C awk -F'\t' 'NR==1 {if($3!="sourceTaxonName" || $43!="targetTaxonName" || $39!="interactionTypeName")exit 1} /visitsFlowersOf|pollinates|flowersVisitedBy|pollinatedBy/{print $3,$43,$39}' >gextract
sha256sum -c source56.sha256
