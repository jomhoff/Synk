
# Synk - Rapid synteny plotting tool using [Compleasm](https://github.com/huangnengCSU/compleasm) outputs
![synk.pdf](https://github.com/user-attachments/files/27210094/synk.pdf)

Synk is a tool to plot synteny using BUSCO genes. With BUSCO genes, synteny is plotted rapidly and avoids the issue of mapping paralogs, sinch BUSCO genes are conserved, single copy orthologs. This makes Synk an effective tool for analysing synteny between distantly related species. 

## Installation
Synk is a python script. Download it!
```
git clone https://github.com/jomhoff/Synk.git
cd Synk
```
Dependencies:
  Pandas;
  Matplotlib;
  Rideogram

See [DEPENDENCIES.md](DEPENDENCIES.md) for full Python, compleasm, miniprot, hmmsearch, R, RIdeogram, and SLURM setup notes.

Recommended conda setup:
```
conda env create -f environment.yml
conda activate synk
Rscript -e 'remotes::install_github("TickingClock1992/RIdeogram")'
```

The conda environment pins Python to 3.9 because current `compleasm` conda builds depend on `sepp`/`dendropy` combinations that can conflict with `python>=3.10`.
  
## Use

### One-shot compleasm wrapper

Synk can now run compleasm first and then make every pairwise plot from one main species to any number of comparison species.

Example with automatic karyotypes generated from FASTA sequence lengths:
```
python synk.py \
  --main_name pfas \
  --main_assembly pfas.fa \
  --compare tiliqua=tiliqua.fa \
  --compare egernia=egernia.fa \
  --lineage sauropsida \
  --threads 16 \
  --outdir synk_output \
  --plot
```

Use `--compare NAME=ASSEMBLY` once for each comparison species. Synk will write:
```
synk_output/
  compleasm/        # one compleasm run per species
  karyotypes/       # auto-generated karyotype and replacement files
  pairwise/         # one Synk result folder per main-vs-comparison pair
```

If compleasm has already been run, add `--reuse_compleasm` and Synk will look for an existing `full_table` file under each species output folder before rerunning compleasm.

You can also provide curated karyotypes and replacement maps. This is useful when you want chromosome labels or ordering to follow a published karyotype instead of FASTA length order:
```
python synk.py \
  --main_name pfas \
  --main_assembly pfas.fa \
  --main_karyotype pfas_karyotype.txt \
  --main_replacement pfas_replacement.txt \
  --compare tiliqua=tiliqua.fa \
  --compare_karyotype tiliqua=tiliqua_karyotype.txt \
  --compare_replacement tiliqua=tiliqua_replacement.txt \
  --lineage sauropsida \
  --outdir synk_output \
  --plot
```

Wrapper inputs:
```
--main_name              Name for the main/reference species
--main_assembly          Main/reference species genome FASTA
--compare NAME=FASTA     Comparison species genome FASTA; repeat for multiple species
--lineage                BUSCO lineage to pass to compleasm
--autolineage            Let compleasm choose the lineage instead of using --lineage
--threads                Threads passed to compleasm (default: 8)
--compleasm              compleasm command or path (default: compleasm)
--compleasm_library      Optional compleasm lineage library path passed with -L
--reuse_compleasm        Reuse existing compleasm full_table outputs when found
--min_contig_length      Minimum FASTA sequence length to include in auto-karyotypes
```

Optional curated karyotype inputs:
```
--main_karyotype                 Main karyotype file
--main_replacement               Main chromosome replacement map
--compare_karyotype NAME=FILE    Comparison karyotype; repeat as needed
--compare_replacement NAME=FILE  Comparison replacement map; repeat as needed
```

### Pairwise mode

Usage example:
```
python synk.py \
  --karyotype1 pfas_karyotype.txt \
  --karyotype2 tiliqua_karyotype.txt \
  --busco1 pfas_busco_format.tsv \
  --busco2 tiliqua_busco_format.tsv \
  --rep1 replacement_pfas.txt \
  --rep2 replacement_tiliqua.txt \
  --outdir output_directory \
  --cmap viridis \
  --plot
```

Required inputs:
```
--karyotype1       First species karyotype file (must have columns: Chr, Start, End, Species)
--karyotype2       Second species karyotype file (same format as above)
--busco1           BUSCO full table from species 1 (full_table_BUSCO.tsv)
--busco2           BUSCO full table from species 2
--rep1             Replacement map for species 1 chromosome names (ie. chr1	1)
--rep2             Replacement map for species 2 chromosome names
--outdir           Directory for output files
```

Optional inputs:
```
--cmap             Colormap for chromosome gradient (default: plasma; other: viridis, magma)
--plot             Include this flag to generate an ideogram PNG/SVG with RIdeogram
--rscript_path     Path to output R script (default: plot_ideogram.R)
--karyo_size       Label text size (default: 5)
--karyo_color      Label text color (default: black)
```

Output Files:
```
- chr_color_map.txt      : Map of chromosome names to colors
- color_replace.txt      : Map of numeric chromosome order to colors
- merged_busco.txt       : Merged BUSCO hits shared between both species
- final_synteny.txt      : Synteny links colored by species 1 chromosome
- dual_karyotype.txt     : Combined karyotype file with label and fill info
- chromosome.png/.svg    : RIdeogram synteny plot (if --plot is used)
```

## Result
<img width="1209" alt="pfas-tiliqua_synteny" src="https://github.com/user-attachments/assets/2d7e9f15-501e-4991-a400-17588c6a1cca" />
This is the result (with labels edited slightly in illustrator)

## Citation
If you use Synk in your work, please cite: 

Hoffman, J.J., Burbrink, F.T., Pyron, R.A., Raxworthy, C.J., 2025. Telomere-to-telomere reference genome of the common five-lined skink, Plestiodon fasciatus (Squamata: Scincidae). https://doi.org/10.1101/2025.07.03.663019

## Multi-assembly panel from existing Compleasm results

Panel mode reuses marker tables and FASTAs to compare all assemblies against
one coordinate reference. It exports an overview, individual dot plots, a
multipage PDF, a searchable HTML index, all-pair marker-overlap metrics, and
original-coordinate anchor files. It requires Matplotlib, but does not require
R/RIdeogram or rerunning Compleasm. Keep `synk.py` and `synk_panel.py` together.

```bash
python synk.py \
  --panel_manifest assemblies.json \
  --panel_reference reference \
  --panel_min_scaffold 100000 \
  --panel_max_scaffolds 200 \
  --outdir panel
```

Minimal `assemblies.json` (relative paths resolve against the manifest folder):

```json
{
  "title": "Synk | Assembly comparison",
  "assemblies": [
    {
      "name": "reference",
      "display_name": "Reference assembly",
      "fasta": "reference.fa",
      "busco": "reference/aves_odb12/full_table_busco_format.tsv",
      "lineage": "aves_odb12",
      "coordinates": "zero-based-half-open"
    },
    {
      "name": "query",
      "display_name": "Query assembly",
      "fasta": "query.fa",
      "busco": "query/aves_odb12/full_table_busco_format.tsv",
      "lineage": "aves_odb12",
      "coordinates": "zero-based-half-open",
      "complete_busco_percent": 98.5,
      "qc_flags": ["Scaffold orientations need validation"]
    }
  ]
}
```

Optional manifest fields:

- `reference_sequences`: ordered reference sequence IDs to display (for example,
  assembled chromosomes only). Missing/duplicate IDs fail validation.
- `reference_labels`: sequence-ID-to-display-label mapping.
- `reference_axis_label`: axis caption for the overview.
- `pending_species`: taxa that are not yet available.
- Per assembly: `species`, `role`, `complete_busco_percent`, and `qc_flags`.
  Reported completeness is supplied provenance, not recalculated from the
  single-copy marker count.

### Interpretation and safeguards

Both raw Compleasm `Gene/Single` tables and BUSCO-format `Busco id/Complete`
tables are supported, including leading comment metadata. Every retained
marker must have exactly one complete hit. Duplicated or otherwise nonunique
markers are excluded instead of silently keeping the last hit. This parser is
also used by the existing pairwise workflow.

Compleasm's table coordinates originate from miniprot PAF and are treated as
**zero-based half-open**. For native BUSCO tables using one-based closed
coordinates, set `coordinates` to `one-based-closed`; starts are converted to
zero-based. Do not guess conventions from the smallest observed coordinate.
Coordinates are validated against the assembly's sequence lengths. FASTA
indexes are reused when available. Assemblies must use the same explicitly
specified marker lineage/release.

Plots select scaffolds by length before reference-informed ordering. The
length threshold and scaffold cap apply to figures only; original coordinates
for **all shared anchors on the selected reference sequences** are exported.
Grey points identify scaffolds with fewer than three shared markers, where
within-scaffold marker order cannot be assessed reliably.

Scaffolds are ordered by their dominant reference chromosome and marker
position, and may be reversed as a whole for display. Each layout records that
choice. These are not chromosome assignments or validated inversions.

The index reports how much sequence and how many markers are actually shown.
Fragmented assemblies can have very little plotted sequence. Missing markers
and blank regions are **unknown**, not demonstrated deletions. A scaffold with
markers from multiple reference chromosomes can indicate a rearrangement,
misassembly, or sparse/ambiguous anchoring; independent validation is required.
The all-pair Jaccard heatmap measures marker availability, not nucleotide
identity, conserved genome fraction, or evolutionary distance.

Panel mode does **not** run Cactus or infer a phylogeny and requires no guide
tree. It does not replace whole-genome alignment or breakpoint validation.

### Outputs

- `index.html`: searchable assembly/QC table and links to figures.
- `assembly_synteny_overview.png/.pdf`: every assembly versus the reference.
- `pairwise_synteny.pdf`: a detailed page for each assembly.
- `pairwise/<name>.png/.svg`: individual dot plots.
- `pairwise/<name>.anchors.jsonl`: all shared marker positions, strands, and IDs.
- `pairwise/<name>.scaffold_layout.json`: explicitly recorded display transforms.
- `marker_overlap.png/.pdf`: marker-availability Jaccard matrix.
- `panel_summary.json`: counts, filter losses, all-pair overlaps, and QC flags.
- `manifest.used.json`: resolved input paths and supplied provenance.

Tests:

```bash
python -m unittest discover -s tests -v
```
