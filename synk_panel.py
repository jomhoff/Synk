"""Multi-assembly BUSCO synteny, preserving scaffold identity and QC context.

This is an anchor visualization, not a structural-variant caller. Compleasm
coordinates are zero-based half-open; native BUSCO inputs can explicitly
declare one-based-closed coordinates in the manifest.
"""
import gzip
import html
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Anchor:
    gene: str
    sequence: str
    start: int
    end: int
    strand: str

    @property
    def midpoint(self):
        return (self.start + self.end) / 2


def load_anchors(path, coordinates="zero-based-half-open"):
    """Read raw Compleasm or BUSCO tables; exclude all nonunique markers."""
    aliases = {
        "gene": {"gene", "busco id", "busco_id", "buscoid"},
        "status": {"status"}, "sequence": {"sequence", "contig", "scaffold"},
        "start": {"gene start", "start"}, "end": {"gene end", "end"},
        "strand": {"strand"},
    }
    if coordinates not in {"zero-based-half-open", "one-based-closed"}:
        raise ValueError("Explicit coordinate convention must be zero-based-half-open or one-based-closed")
    records = defaultdict(list)
    header = None
    with Path(path).open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            normalized = [f.lstrip("# ").strip().lower() for f in fields]
            if header is None:
                found = {k: next((i for i, name in enumerate(normalized) if name in names), None)
                         for k, names in aliases.items()}
                if all(found[k] is not None for k in ("gene", "status", "sequence", "start", "end")):
                    header = found
                elif not line.startswith("#"):
                    raise ValueError(f"{path}:{number}: unsupported BUSCO header")
                continue
            if line.startswith("#"):
                continue
            if len(fields) <= header["status"]:
                raise ValueError(f"{path}:{number}: malformed marker row")
            gene = fields[header["gene"]].strip().lower()
            status = fields[header["status"]].strip().lower()
            if status not in {"complete", "single", "complete and single-copy"}:
                records[gene].append(None)
                continue
            try:
                sequence = fields[header["sequence"]].strip()
                start, end = int(fields[header["start"]]), int(fields[header["end"]])
                strand = fields[header["strand"]].strip() if header["strand"] is not None else "."
            except (ValueError, IndexError) as error:
                raise ValueError(f"{path}:{number}: invalid complete marker") from error
            if coordinates == "one-based-closed":
                start -= 1
            # Do not silently normalize reversed coordinates or infer strand.
            if not sequence or start < 0 or end <= start or strand not in {"+", "-", "."}:
                raise ValueError(f"{path}:{number}: invalid coordinates or strand")
            records[gene].append(Anchor(gene, sequence, start, end, strand))
    if header is None:
        raise ValueError(f"No compatible marker header in {path}")
    anchors = {g: hits[0] for g, hits in records.items() if len(hits) == 1 and hits[0] is not None}
    stats = dict(markers_in_table=len(records), single_copy_complete=len(anchors),
                 nonunique_markers=sum(len(v) > 1 for v in records.values()),
                 incomplete_or_nonunique_markers=len(records) - len(anchors),
                 coordinate_system="zero-based-half-open")
    return anchors, stats


def sequence_lengths(fasta):
    fasta = Path(fasta)
    if not fasta.is_file():
        raise ValueError(f"Assembly does not exist: {fasta}")
    index = Path(str(fasta) + ".fai")
    if index.exists():
        pairs = [line.rstrip().split("\t")[:2] for line in index.open() if line.strip()]
        result = {name: int(length) for name, length in pairs}
        if len(result) != len(pairs):
            raise ValueError(f"Duplicate sequence in {index}")
    else:
        opener = gzip.open if fasta.suffix == ".gz" else open
        result, name = {}, None
        with opener(fasta, "rt") as handle:
            for line in handle:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    if name in result:
                        raise ValueError(f"Duplicate sequence {name} in {fasta}")
                    result[name] = 0
                elif line.strip():
                    if name is None:
                        raise ValueError(f"Sequence before FASTA header in {fasta}")
                    result[name] += len(line.strip())
    if not result or any(v <= 0 for v in result.values()):
        raise ValueError(f"Empty or invalid sequence lengths in {fasta}")
    return result


def scaffold_layout(anchors, reference, lengths, ref_order, minimum, maximum):
    """Order for display only; never join scaffolds or infer ancestral events."""
    rank = {name: i for i, name in enumerate(ref_order)}
    groups = defaultdict(list)
    for gene, anchor in anchors.items():
        if gene in reference and reference[gene].sequence in rank:
            groups[anchor.sequence].append((anchor, reference[gene]))
    # Select by length before reference-informed ordering, avoiding cherry-picking anchors.
    chosen = sorted((s for s, n in lengths.items() if n >= minimum),
                    key=lambda s: (-lengths[s], s))[:maximum]
    layout = []
    for sequence in chosen:
        hits = groups.get(sequence, [])
        chrom_counts = Counter(r.sequence for _, r in hits)
        dominant = min(chrom_counts, key=lambda c: (-chrom_counts[c], rank[c])) if chrom_counts else None
        main = [(q.midpoint, r.midpoint) for q, r in hits if r.sequence == dominant]
        if len(main) >= 3:
            mq = sum(q for q, _ in main) / len(main)
            mr = sum(r for _, r in main) / len(main)
            reverse = sum((q - mq) * (r - mr) for q, r in main) < 0
        else:
            reverse = False
        layout.append(dict(sequence=sequence, length=lengths[sequence],
                           dominant_reference_sequence=dominant,
                           dominant_fraction=chrom_counts[dominant] / len(hits) if hits else None,
                           shared_anchors=len(hits), display_reverse=reverse,
                           median_reference_position=sorted(r for _, r in main)[len(main)//2] if main else None))
    layout.sort(key=lambda r: (rank.get(r["dominant_reference_sequence"], len(rank)),
                               r["median_reference_position"] if r["median_reference_position"] is not None else math.inf,
                               r["sequence"]))
    gap = max(sum(r["length"] for r in layout) / 2000, 1)
    offset = 0
    for row in layout:
        row["display_offset"] = offset
        offset += row["length"] + gap
    return layout


def safe_name(name):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name).strip(".") or "assembly"


def _load_manifest(path, reference_name):
    path = Path(path).resolve()
    manifest = json.loads(path.read_text())
    if not isinstance(manifest, dict) or not isinstance(manifest.get("assemblies"), list):
        raise ValueError("Manifest must be an object with an assemblies list")
    rows = manifest["assemblies"]
    if len(rows) < 2:
        raise ValueError("Panel manifest needs at least two assemblies")
    names, slugs, datasets = set(), set(), set()
    for row in rows:
        if not isinstance(row, dict) or any(not isinstance(row.get(k), str) or not row[k].strip()
                                            for k in ("name", "fasta", "busco", "lineage")):
            raise ValueError("Each assembly needs nonempty name, fasta, busco and lineage strings")
        name = row["name"]
        if not isinstance(row.get("qc_flags", []), list) or not all(isinstance(x,str) for x in row.get("qc_flags", [])):
            raise ValueError(f"QC flags must be a list of strings: {name}")
        pct=row.get("complete_busco_percent")
        if pct is not None and (not isinstance(pct,(int,float)) or not math.isfinite(pct) or not 0<=pct<=100):
            raise ValueError(f"Complete BUSCO percentage must be finite and between 0 and 100: {name}")
        if name in names or safe_name(name) in slugs:
            raise ValueError(f"Duplicate or colliding assembly name: {name}")
        names.add(name); slugs.add(safe_name(name))
        if not row.get("lineage"):
            raise ValueError(f"Explicit lineage/release is required for {name}")
        datasets.add(row["lineage"])
        for key in ("fasta", "busco"):
            source = Path(row[key])
            row[key] = str(source if source.is_absolute() else path.parent / source)
    if len(datasets) != 1:
        raise ValueError(f"Mixed marker lineages/releases: {sorted(datasets)}")
    if reference_name not in names:
        raise ValueError(f"Reference not present: {reference_name}")
    return manifest, rows


def run_panel(manifest_path, reference_name, outdir, min_scaffold=100000, max_scaffolds=200):
    if min_scaffold < 0 or max_scaffolds < 1:
        raise ValueError("Scaffold cutoff must be >=0 and maximum must be >=1")
    manifest, rows = _load_manifest(manifest_path, reference_name)
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True)
    pairdir = out / "pairwise"; pairdir.mkdir(exist_ok=True)
    data = {}
    for row in rows:
        anchors, stats = load_anchors(row["busco"], row.get("coordinates", "zero-based-half-open"))
        lengths = sequence_lengths(row["fasta"])
        for anchor in anchors.values():
            if anchor.sequence not in lengths or anchor.end > lengths[anchor.sequence]:
                raise ValueError(f"{row['name']}: marker {anchor.gene} is outside the assembly; check table provenance/coordinates")
        data[row["name"]] = dict(row=row, anchors=anchors, lengths=lengths, stats=stats)
    ref = data[reference_name]
    requested = manifest.get("reference_sequences")
    ref_order = requested or sorted(ref["lengths"], key=lambda s: (-ref["lengths"][s], s))
    if len(set(ref_order)) != len(ref_order) or any(s not in ref["lengths"] for s in ref_order):
        raise ValueError("Reference sequence list contains duplicates or unknown sequences")
    # Sequences without any reference marker do not contribute to this anchor view.
    anchored_sequences = {a.sequence for a in ref["anchors"].values()}
    ref_order = [s for s in ref_order if s in anchored_sequences]
    if not ref_order:
        raise ValueError("Reference has no single-copy complete anchors on the selected sequences")
    allowed = set(ref_order)
    selected_ref = {g: a for g, a in ref["anchors"].items() if a.sequence in allowed}
    ref_offsets, offset = {}, 0
    ref_gap = sum(ref["lengths"][s] for s in ref_order) / 250
    for sequence in ref_order:
        ref_offsets[sequence] = offset
        offset += ref["lengths"][sequence] + ref_gap
    ref_extent = offset - ref_gap
    comparisons = []
    for row in rows:
        item = data[row["name"]]
        shared = sorted(set(selected_ref) & set(item["anchors"]))
        layout = scaffold_layout(item["anchors"], selected_ref, item["lengths"], ref_order,
                                 min_scaffold, max_scaffolds)
        lookup = {r["sequence"]: r for r in layout}
        points, links = [], []
        for gene in shared:
            r, q = selected_ref[gene], item["anchors"][gene]
            links.append(dict(gene=gene,reference_sequence=r.sequence,reference_start=r.start,
                              reference_end=r.end,reference_strand=r.strand,
                              query_sequence=q.sequence,query_start=q.start,query_end=q.end,query_strand=q.strand))
            if q.sequence in lookup:
                block = lookup[q.sequence]
                y = q.midpoint if not block["display_reverse"] else block["length"] - q.midpoint
                points.append((ref_offsets[r.sequence]+r.midpoint, block["display_offset"]+y, r.sequence, block["shared_anchors"] >= 3))
        filename = safe_name(row["name"])
        with (pairdir / (filename + ".anchors.jsonl")).open("w") as handle:
            for link in links:
                handle.write(json.dumps(link) + "\n")
        (pairdir / (filename + ".scaffold_layout.json")).write_text(json.dumps(layout, indent=2))
        total = sum(item["lengths"].values())
        result = dict(name=row["name"], display_name=row.get("display_name",row["name"]),
                      species=row.get("species"),role=row.get("role","ingroup"),
                      complete_busco_percent=row.get("complete_busco_percent"),
                      qc_flags=row.get("qc_flags",[]),
                      **item["stats"],assembly_bases=total,assembly_sequences=len(item["lengths"]),
                      shared_reference_anchors=len(shared),plotted_anchors=len(points),
                      anchors_on_scaffolds_with_at_least_3_shared_markers=sum(p[3] for p in points),
                      plotted_scaffolds=len(layout),plotted_sequence_bases=sum(r["length"] for r in layout),
                      plotted_sequence_fraction=sum(r["length"] for r in layout)/total,
                      excluded_shared_anchors=len(shared)-len(points),
                      display_reversed_scaffolds=sum(r["display_reverse"] for r in layout),
                      multi_reference_scaffolds=sum((r["dominant_fraction"] or 1)<.9 and r["shared_anchors"]>=5 for r in layout),
                      anchor_file="pairwise/"+filename+".anchors.jsonl")
        comparisons.append(result)
        item.update(points=points,layout=layout,result=result)
    names = [r["name"] for r in rows]
    shared_counts = [[len(set(data[x]["anchors"]) & set(data[y]["anchors"])) for y in names] for x in names]
    union_counts = [[len(set(data[x]["anchors"]) | set(data[y]["anchors"])) for y in names] for x in names]
    overlap = [[shared_counts[i][j]/union_counts[i][j] if union_counts[i][j] else None
                for j in range(len(names))] for i in range(len(names))]
    report = dict(reference=reference_name,lineage=rows[0]["lineage"],assemblies=comparisons,
                  reference_sequences=ref_order,minimum_scaffold_length=min_scaffold,
                  maximum_plotted_scaffolds=max_scaffolds,all_pair_shared_markers=shared_counts,
                  all_pair_marker_jaccard=overlap,
                  interpretation=["Gene-anchor synteny, not a whole-genome alignment or validated SV callset",
                    "Only one complete single-copy marker per gene and assembly is retained",
                    "Scaffolds are reordered and optionally reversed for display; raw coordinates remain in anchor files",
                    "Blank regions or missing markers are unknown, not demonstrated deletions",
                    "Multi-reference scaffolds may reflect rearrangements, misassembly or sparse anchors",
                    "BUSCO recovery and anchor overlap measure marker availability, not percent genome identity"],
                  pending_species=manifest.get("pending_species",[]))
    (out/"panel_summary.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    (out/"manifest.used.json").write_text(json.dumps(manifest,indent=2))
    render_panel(data,names,reference_name,ref_order,ref_offsets,ref_extent,manifest,out,overlap)
    return report


def render_panel(data,names,reference_name,ref_order,ref_offsets,ref_extent,manifest,out,overlap):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    import numpy as np
    colors = {s: plt.get_cmap("turbo")(i/max(1,len(ref_order)-1)) for i,s in enumerate(ref_order)}
    labels = manifest.get("reference_labels",{})
    def draw(ax,name,detail=False):
        d=data[name]; r=d["result"]
        if d["points"]:
            xs,ys,chroms,supported=zip(*d["points"])
            ax.scatter(np.asarray(xs)/1e6,np.asarray(ys)/1e6,
                       c=[colors[c] if ok else "#999999" for c,ok in zip(chroms,supported)],
                       s=3 if detail else 1.5,alpha=.8,linewidths=0,rasterized=True)
            for block in d["layout"]:
                if block["shared_anchors"] and (detail or len(d["layout"]) <= 300):
                    ax.axhline(block["display_offset"]/1e6,color="#aab2bb",lw=.25,alpha=.4)
            extent=max(b["display_offset"]+b["length"] for b in d["layout"])
            ax.set_ylim(0,extent/1e6)
        else:
            ax.text(.5,.5,"No shared markers on scaffolds\npassing display filters",ha="center",va="center",transform=ax.transAxes,fontsize=9)
        for chrom in ref_order:
            ax.axvline(ref_offsets[chrom]/1e6,color="#aab2bb",lw=.3,alpha=.4)
        ax.set_xlim(0,ref_extent/1e6)
        pct=r['complete_busco_percent']
        status=f"BUSCO {pct:.2f}%" if pct is not None else "BUSCO not supplied"
        title=f"{r['display_name']}\n{status} | {r['plotted_anchors']:,}/{r['shared_reference_anchors']:,} shared anchors shown | {r['plotted_sequence_fraction']:.0%} of assembly shown"
        ax.set_title(title,fontsize=10 if detail else 8,color="#b45309" if pct is not None and pct<90 else "#172b3a")
        ax.set_xlabel("Reference position (Mb)" if manifest.get('reference_axis_label') is None else manifest['reference_axis_label'],fontsize=9 if detail else 7)
        ax.set_ylabel("Query scaffold display position (Mb)",fontsize=9 if detail else 7)
        ax.tick_params(labelsize=8 if detail else 6)
        ax.spines[['top','right']].set_visible(False)
        if detail and len(ref_order)<=45:
            labelled=[c for c in ref_order if labels.get(c,c) in {str(i) for i in range(1,11)} | {"Z","W"}]
            ticks=[(ref_offsets[c]+data[reference_name]['lengths'][c]/2)/1e6 for c in labelled]
            ax.set_xticks(ticks,[labels.get(c,c) for c in labelled],rotation=90,fontsize=7)
            ax.set_xlabel("Major reference chromosomes; complete chromosome color key below")
    ncols=4; nrows=math.ceil(len(names)/ncols)
    fig,axes=plt.subplots(nrows,ncols,figsize=(20,3.35*nrows),squeeze=False)
    for ax,name in zip(axes.flat,names):draw(ax,name)
    for ax in list(axes.flat)[len(names):]:ax.axis('off')
    fig.suptitle(manifest.get("title","Synk | Assembly synteny"),fontsize=20,x=.07,ha='left')
    fig.text(.07,.015,"Single-copy BUSCO anchors; scaffold order/orientation normalized for display. Missing data are not deletions.\nGrey dots: scaffolds with fewer than 3 shared markers. Grey lines: sequence boundaries. No validated SV calls.",fontsize=9)
    fig.tight_layout(rect=(.02,.045,.99,.965))
    for ext in ['png','pdf']:fig.savefig(out/f'assembly_synteny_overview.{ext}',dpi=180)
    plt.close(fig)
    with PdfPages(out/'pairwise_synteny.pdf') as pdf:
        for name in names:
            fig,ax=plt.subplots(figsize=(13,9));draw(ax,name,True)
            fig.text(.07,.015,"Display-normalized scaffold order and orientation; inspect raw anchor coordinates before biological interpretation.",fontsize=9)
            from matplotlib.patches import Patch
            fig.legend(handles=[Patch(facecolor=colors[c],label=labels.get(c,c)) for c in ref_order],
                       loc='lower center',bbox_to_anchor=(.5,.045),ncol=min(14,len(ref_order)),
                       frameon=False,fontsize=7,title='Reference chromosome colors',title_fontsize=8)
            fig.tight_layout(rect=(.02,.14,.99,.98));pdf.savefig(fig,dpi=160)
            for ext in ['svg','png']:fig.savefig(out/'pairwise'/(safe_name(name)+'.'+ext),dpi=150)
            plt.close(fig)
    fig,ax=plt.subplots(figsize=(12,11));array=np.array([[v if v is not None else float('nan') for v in row] for row in overlap])
    image=ax.imshow(array,vmin=0,vmax=1,cmap='viridis');display=[data[n]['result']['display_name'] for n in names]
    ax.set_xticks(range(len(names)),display,rotation=90,fontsize=7);ax.set_yticks(range(len(names)),display,fontsize=7)
    ax.set_title('Single-copy marker availability overlap\nJaccard index; not nucleotide identity or an evolutionary distance')
    fig.colorbar(image,ax=ax,label='Shared / union of recovered single-copy markers',shrink=.7)
    fig.tight_layout();fig.savefig(out/'marker_overlap.png',dpi=160);fig.savefig(out/'marker_overlap.pdf');plt.close(fig)
    write_index(out,data,names,reference_name)


def write_index(out,data,names,reference_name):
    rows=[]
    for name in names:
        r=data[name]['result'];stem=safe_name(name);pct=r['complete_busco_percent']
        cells=[f'<a href="pairwise/{stem}.svg">{html.escape(r["display_name"])}</a>',
               f'{pct:.2f}%' if pct is not None else 'Not supplied',f'{r["assembly_sequences"]:,}',
               f'{r["shared_reference_anchors"]:,}',f'{r["plotted_anchors"]:,}',
               f'{r["plotted_sequence_fraction"]:.1%}',html.escape('; '.join(r['qc_flags']))]
        rows.append('<tr>'+''.join('<td>'+c+'</td>' for c in cells)+'</tr>')
    document='''<!doctype html><html lang="en"><meta charset="utf-8"><title>Synk assembly comparisons</title>
<style>body{font:15px system-ui;max-width:1500px;margin:40px auto;padding:0 24px;color:#172b3a;background:#fafbfc}h1{font-size:32px}table{border-collapse:collapse;width:100%;font-size:13px}td,th{text-align:left;padding:10px;border-bottom:1px solid #dce2e8}th{background:#eaf0f5;position:sticky;top:0}img{width:100%;background:white}a{color:#075a9c}input{padding:10px;width:360px;margin:12px 0}.note{padding:16px;background:#fff3d6;line-height:1.6}</style>
<h1>Synk · Assembly synteny</h1><p>Single-copy BUSCO anchors. Coordinate reference: __REFERENCE__.</p>
<p class="note">Scaffolds are reordered and may be reversed for display. Grey dots indicate fewer than three shared markers on a scaffold, insufficient to assess within-scaffold order. This does not establish inversions. Missing markers and blank regions are unknown, not demonstrated deletions. Fragmentation and the display cutoff can hide much of an assembly; the shown fraction is reported below. These are gene-anchor comparisons, not Cactus whole-genome alignments.</p>
<p><a href="assembly_synteny_overview.pdf">Overview PDF</a> · <a href="pairwise_synteny.pdf">All pairwise pages</a> · <a href="marker_overlap.pdf">Marker availability PDF</a> · <a href="panel_summary.json">Metrics and provenance</a></p>
<input id="filter" aria-label="Filter assemblies" placeholder="Filter species, assembly, or QC flag"><table><thead><tr><th>Assembly</th><th>Complete BUSCO</th><th>Sequences</th><th>Shared anchors</th><th>Plotted anchors</th><th>Assembly shown</th><th>QC flags</th></tr></thead><tbody>'''+''.join(rows)+'''</tbody></table>
<h2>Assembly synteny overview</h2><img src="assembly_synteny_overview.png" alt="Dot plots comparing every assembly with the reference">
<h2>Marker availability</h2><img src="marker_overlap.png" alt="Pairwise overlap of recovered single-copy BUSCO markers">
<script>document.getElementById('filter').addEventListener('input',function(){const q=this.value.toLowerCase();document.querySelectorAll('tbody tr').forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(q))})</script></html>'''
    (out/'index.html').write_text(document.replace("__REFERENCE__", html.escape(data[reference_name]["result"]["display_name"])))
