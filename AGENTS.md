# bio-inter-graph

Python library (`biointergraph`) for integrating public DNA, RNA, and protein interaction data into a human K562 graph (hg38). Package code lives in `biointergraph/`, tests in `tests/`.

## Development

- Use Python 3.10 or later. From the repository root, install in a virtual environment with `python -m pip install -e '.[dev]'` and run `python -m pytest -q`. An editable install keeps imports tied to this checkout. `biointergraph.__version__` comes from installed distribution metadata.
- The tests cover `remote_file2local`. Use small fixtures or fixed local snapshots for routine checks. Full graph rebuilds require external downloads and substantial time, memory, and disk space.
- Keep dependencies flowing from `interactions/` and `ids_info/` toward `ids_mapping/`, `annotations/`, `ids/`, and `shared.py`. Check for circular imports when moving code across layers.

## Node identity and attributes

| Prefix | Entity | Identity source |
|---|---|---|
| `YAGID` | Gene or RNA | Connected components of aliases including Entrez, ENSG, ENST, RefSeq NM/NR, and EXTG. |
| `YAPID` | Protein | Connected components of UniProt accessions, ENSP, BioGRID IDs, and `SYMBOL:<name>` aliases. |
| `YALID` | DNA locus | K562 ChromHMM bins of up to 500 bp, filtered against the ENCODE blacklist and annotated with SPIN. |

Each prefix is followed by seven digits. The bundled `static/id2yagid.json`, `static/id2yapid.json`, and `static/chromhmm_500.tsv.gz` define the published namespace. Treat a change to these tables as a migration of graph identity and version it with dependent edge lists and analyses. The ChromHMM table also has a checksum enforced by the loader.

`id2yagid` and `id2yapid` accept pandas Series. The RNA mapping removes version suffixes. Both preserve unmapped inputs by default, so validate the output namespace or use `strict=True` when all inputs must map. The reverse lookups expose multiple aliases per node. `yapid2best_id` can choose randomly among aliases of the same type.

Graph constructors attach `dataset` and `weight` to edges. Biological node attributes are joined separately. Use `describe_nodes` for topology, aliases, and optional RNA biotype and ChromHMM state. Its neighbor-type counts include the focal node. Use `annotations.load_chromhmm_annotation` for locus coordinates and chromatin states, and `ids_info` for RNA biotype and localization, protein nuclear localization, MobiDB disorder, and AICAP/LLPS annotations.

## Loading and building graphs

- The configured sources and parameters live in `interactions/graph.py::build_main_graph`. Each loader registered there returns a DataFrame with two canonical ID columns and `weight`, one row per unordered pair, with no self-loops. Interval-based loaders use helpers in `annotations/` for chromosome aliases and overlaps. Check assembly, coordinate convention, strandedness, and how the particular loader resolves ties. `summarize_pairwise` supports Fisher's exact test, BH correction, and PMI.
- `_wrapper` standardizes endpoint names, sorts endpoints, validates unique pairs, and saves raw per-dataset weights. It replaces each weight with `rank/(N+1)` within that dataset. The merged undirected NetworkX graph stores the maximum rank and comma-separated source labels. To recover per-source scores, use the per-dataset tables. Canonicalize endpoint order before joining serialized edge lists. For shortest paths, explicitly convert edge strength into a cost.
- `build_main_graph()` and `build_light_graph()` query GitHub for the latest release asset and use the file cache for the download. For reproducible or offline work, load a pinned local edge list directly. `build_main_graph(rebuild=True)` runs the configured loaders, keeps the largest component, and writes `edges.tsv.gz`. The current `build_light_graph(rebuild=True)` starts with release main because it calls `build_main_graph` without forwarding `rebuild`. It filters mRNA, degree-one DNA, and nodes without RNA or protein contacts, then keeps the largest component and writes `edges_light.tsv.gz`.
- The cache root is `${XDG_CACHE_HOME:-~/.cache}/bio-inter-graph`. `joblib/` caches function results, `fsspec/` caches downloads and URL metadata, and `datasets/` holds raw-weight edge lists. `_read_tsv` defaults to string columns and chunked reads. Cast numeric columns explicitly and validate upstream schemas when a loader assertion fails.
- To add a source, implement a cached loader, export it from `interactions/__init__.py`, register it with parameters in `build_main_graph`, and add provenance in `graph_datasets_stats`. Most defaults target human/K562. `load_rdsprite_data` returns cluster-level data and uses H1 by default. It runs outside the graph build.

## Analysis API

`interactions/graph.py` and `interactions/analysis.py` provide graph summaries, neighbor queries, random walks, common-neighbor features, and dataset composition. `detect_communities` uses NetworkX Louvain and can annotate communities with GO enrichment and nuclear fraction. `describe_edges` can split dataset labels and symmetrize endpoints. For edge weights, read graph edge attributes or the original edge table. When interpreting centrality, account for coverage differences across datasets and node types.
