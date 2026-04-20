# Cytoscape Network Import

The pipeline produces two files per condition for import into Cytoscape:

- `edge_list.tsv`: network edges with weights
- `node_list.tsv`: node attributes (module color)

## Edge list format

```
gene1	gene2	weight	gene1_symbol	gene2_symbol
ENSG00000000003	ENSG00000000005	0.4523	TSPAN6	TNMD
...
```

| Column | Description |
|--------|-------------|
| `gene1` | Source gene Ensembl ID |
| `gene2` | Target gene Ensembl ID |
| `weight` | TOM similarity weight (> 0.1 for tumor, > 0.3 for normal by default) |
| `gene1_symbol` | Source gene HGNC symbol |
| `gene2_symbol` | Target gene HGNC symbol |

The edge list includes at most 5 neighbors per gene (top-5 by TOM weight).

## Node list format

```
gene_symbol	module_color
TSPAN6	blue
TNMD	red
...
```

## Importing into Cytoscape

### Method 1: File -> Import -> Network from File

1. Open Cytoscape (>= 3.9.1)
2. File -> Import -> Network from File
3. Select `edge_list.tsv`
4. Set:
   - Source Node: `gene1_symbol`
   - Target Node: `gene2_symbol`
   - Edge Attribute: `weight` (Continuous)
5. Click OK

### Method 2: CyREST (automated)

```python
import requests

# Import edge list
with open("results/smk_r/tumor/edge_list.tsv") as f:
    tsv_data = f.read()

requests.post(
    "http://localhost:1234/v1/networks?format=edgeList",
    data=tsv_data,
    headers={"Content-Type": "text/tab-separated-values"}
)
```

## Adding node attributes

1. File -> Import -> Table from File
2. Select `node_list.tsv`
3. Map `gene_symbol` to the node name column
4. `module_color` will become a node attribute

## Styling by module

1. Style tab -> Node Fill Color
2. Map `module_color` attribute to hex colors
3. Use the WGCNA color map (blue, red, green, yellow, brown, turquoise, pink, ...)

## Filtering by module

To view only a specific module (e.g., "blue"):

1. Select -> Nodes -> By Color -> blue
2. Edit -> Create Network from Selected Nodes and Edges
