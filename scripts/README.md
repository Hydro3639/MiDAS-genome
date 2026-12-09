# Scripts

This directory contains general analysis scripts and reusable workflows used in the MiDAS genome project.  
Unlike the figure-specific scripts in `analysis/scripts`, the scripts in this directory are **not tied to individual figures** and are intended for exploratory analyses, data processing, and intermediate result generation.

## Workflows

| Folder | Content |
| --- | --- |
| [`catalog_overlap/`](catalog_overlap/) | Identify shared and catalog-specific genomes between two genome catalogs using skani ANI and aligned fraction. |
| [`genome_quality_classification/`](genome_quality_classification/) | MIMAG-standard genome quality classification from CheckM2 estimates, GTDB-Tk domain assignments and Bakta, Barrnap and tRNAscan-SE RNA annotations. |
| [`rrna_gene_extraction/`](rrna_gene_extraction/) | Extract length-qualified rRNA genes and putatively intact 16S–23S–5S operons from `genome_quality_classification` outputs. |

Each workflow folder has its own README describing requirements, configuration and outputs.

## Example scripts

This section provides brief usage examples for the standalone Python scripts in this directory.  
They summarize the species abundance profile in [`data/`](../data/) and print their results to standard output. All four need Python 3, and `genus_report.py` and `id_set_report.py` also need NumPy. For full command-line options, run each script with the `-h` flag.

By default, the scripts read `data/midas.hq.spRep.abun.profile.tsv` and, where needed, `data/wwtp_sample_sim.metadata.tsv` from this repository. Use `-f` and `-m` to supply other files. The examples below are run from this `scripts/` directory.

----------

### `genus_report.py`

Summarize **species-level abundance patterns** for a given genus across global and Danish WWTP samples.

**Use case**  
Use this script to explore how species within a specific genus (e.g. _Accumulibacter_) are distributed across samples and regions.

**Basic usage**

```bash
python3 genus_report.py \
  -g Accumulibacter \
  -f ../data/midas.hq.spRep.abun.profile.tsv \
  --global-end 84
```

**Key arguments**

-   `-g / --genus`  
    Text to match within the GTDB genus name (case-sensitive). Matching uses substrings, so `Nitrospira` also includes `Nitrospira_A` and `Nitrospira_D`.
    
-   `-f / --file`  
    Input TSV file containing species-level abundances and taxonomy.
    
-   `--global-end`  
    Last column index (1-based) corresponding to globally collected WWTP samples.  
    Columns after this index are treated as Denmark-collected samples.

**Output**  
An overall summary, per-species abundance statistics and a long table of every non-zero abundance.
    
----------

### `id_set_report.py`

Summarize **species-level abundance patterns** for a user-defined set of species IDs.

**Use case**

Use this script to analyze abundance patterns for:

-   Candidate species for naming
-   Functional guilds
-   Manually curated species sets

**Basic usage**

```bash
python3 id_set_report.py \
  -i pao_species_ids.txt \
  -L PAOs \
  -f ../data/midas.hq.spRep.abun.profile.tsv \
  --global-end 84
```

**Key arguments**

-   `-i / --id-file`  
    Text file containing species IDs of interest (one ID per line; lines starting with `#` are skipped).
    
-   `-L / --label`  
    Label for the ID set, used in the output summary header.
    
-   `-f / --file`  
    Input TSV file containing species-level abundances and taxonomy.
    
-   `--global-end`  
    Last column index (1-based) corresponding to global WWTP samples.

**Output**  
The same three sections as `genus_report.py`, for the selected species.

----------

### `rank_species_within_genus.py`

Rank **species within a given genus** by their highest observed abundance across global WWTP samples.

**Use case**  

Use this script to identify the most abundant or most widely detected species within a genus, for example, when:

-   Prioritizing species for naming or curation
-   Comparing dominant species across treatment configurations
-   Selecting representative species for downstream analyses
   
**Basic usage**

```bash
python3 rank_species_within_genus.py \
  -i Accumulibacter \
  -f ../data/midas.hq.spRep.abun.profile.tsv \
  -m ../data/wwtp_sample_sim.metadata.tsv \
  --global-end 84
```

**Optional filters**

```bash
python3 rank_species_within_genus.py \
  -i Accumulibacter \
  -f ../data/midas.hq.spRep.abun.profile.tsv \
  -m ../data/wwtp_sample_sim.metadata.tsv \
  --process-filter "C,N,DN,P" \
  --detect-cutoff 0.1 \
  --global-end 84
```

**Key arguments**

-   `-i / --input-genus`  
    Exact GTDB genus name to query (e.g. `Accumulibacter`; a `g__` prefix is accepted). Unlike `genus_report.py`, suffixed genera such as `Nitrospira_A` must be named in full.
    
-   `-f / --file`  
    Input TSV file containing species-level abundances and taxonomy.
    
-   `-m / --metadata`  
    Sample metadata table including treatment process information.
    
-   `--global-end`  
    Last column index (1-based) corresponding to global WWTP samples. Only these samples are ranked.
    
-   `--process-filter`  
    Keep only samples whose `Process_type` equals this value exactly, e.g. `"C,N,DN,P"`  
    (default `"none"` disables filtering).
    
-   `--detect-cutoff`  
    A species counts as detected in a sample when its abundance (%) is greater than this value  
    (default: `0`, i.e. any non-zero abundance).

**Output**  
A tab-separated table with one row per species, sorted by highest abundance. `seqcode_candidates` is `Y` when the GTDB species name is empty or a placeholder such as `Accumulibacter sp017302455`.

----------

### `rank_species_by_set.py`

Rank a **user-defined set of species** by their highest observed abundance across global WWTP samples.

**Use case**  

Use this script to rank species belonging to:

-   Functional guilds (e.g. PAOs, GAOs)
-   Candidate species sets for naming
-   Curated taxonomic or ecological groups
   
**Basic usage**

```bash
python3 rank_species_by_set.py \
  -S comammox_species_ids.txt \
  -f ../data/midas.hq.spRep.abun.profile.tsv \
  -m ../data/wwtp_sample_sim.metadata.tsv \
  --global-end 84
```

**Optional filters**

```bash
python3 rank_species_by_set.py \
  -S comammox_species_ids.txt \
  -f ../data/midas.hq.spRep.abun.profile.tsv \
  -m ../data/wwtp_sample_sim.metadata.tsv \
  --process-filter "C,N,DN,P" \
  --detect-cutoff 0.1 \
  --global-end 84
```

**Key arguments**

-   `-S / --species-set`  
    File containing species IDs of interest (one ID per line; lines starting with `#` are skipped).
    
-   `-f / --file`  
    Input TSV file containing species-level abundances and taxonomy.
    
-   `-m / --metadata`  
    Sample metadata table including treatment process information.
    
-   `--global-end`  
    Last column index (1-based) corresponding to global WWTP samples. Only these samples are ranked.
    
-   `--process-filter`  
    Keep only samples whose `Process_type` equals this value exactly, e.g. `"C,N,DN,P"`  
    (default `"none"` disables filtering).
    
-   `--detect-cutoff`  
    A species counts as detected in a sample when its abundance (%) is greater than this value  
    (default: `0`).

**Output**  
The same table as `rank_species_within_genus.py`, for the selected species.
