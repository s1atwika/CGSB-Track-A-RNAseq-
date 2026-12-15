from collections import defaultdict
import re

go_dir = "analysis/go_enrichment"

obo_file = f"{go_dir}/go-basic.obo"
mapping_file = f"{go_dir}/gene2go.tsv"
output_file = f"{go_dir}/gene2go_propagated.tsv"

# Parse GO ontology
terms = {}
current = None

with open(obo_file) as f:
    for line in f:
        line = line.strip()

        if line == "[Term]":
            if current and current.get("id"):
                terms[current["id"]] = current
            current = {
                "id": None,
                "name": None,
                "namespace": None,
                "obsolete": False,
                "parents": set()
            }

        elif line.startswith("["):
            if current and current.get("id"):
                terms[current["id"]] = current
            current = None

        elif current is not None:
            if line.startswith("id: GO:"):
                current["id"] = line[4:]

            elif line.startswith("name: "):
                current["name"] = line[6:]

            elif line.startswith("namespace: "):
                current["namespace"] = line[11:]

            elif line == "is_obsolete: true":
                current["obsolete"] = True

            elif line.startswith("is_a: GO:"):
                parent = line.split()[1]
                current["parents"].add(parent)

            elif line.startswith("relationship: part_of GO:"):
                parent = line.split()[2]
                current["parents"].add(parent)

if current and current.get("id"):
    terms[current["id"]] = current

# Keep active GO terms
terms = {
    go: data for go, data in terms.items()
    if not data["obsolete"]
}

print("Active ontology terms:", len(terms))

# Map GO aspects to ontology namespaces
aspect_namespace = {
    "P": "biological_process",
    "F": "molecular_function",
    "C": "cellular_component"
}

# Build valid parent relationships
parents = {}

for go, data in terms.items():
    parents[go] = {
        p for p in data["parents"]
        if p in terms
        and terms[p]["namespace"] == data["namespace"]
    }

# Cache ancestor sets
ancestor_cache = {}

def get_ancestors(go):
    if go in ancestor_cache:
        return ancestor_cache[go]

    visited = set()
    stack = list(parents.get(go, set()))

    while stack:
        parent = stack.pop()

        if parent in visited:
            continue

        visited.add(parent)
        stack.extend(parents.get(parent, set()) - visited)

    ancestor_cache[go] = visited
    return visited

# Read direct gene-to-GO associations
direct = set()

with open(mapping_file) as f:
    for line in f:
        fields = line.rstrip("\n").split("\t")

        if len(fields) < 3:
            continue

        gene, go, aspect = fields[:3]

        if go not in terms:
            continue

        if aspect not in aspect_namespace:
            continue

        if terms[go]["namespace"] != aspect_namespace[aspect]:
            continue

        direct.add((gene, go, aspect))

# Propagate each direct annotation to its ancestors
propagated = set(direct)

for gene, go, aspect in direct:
    for ancestor in get_ancestors(go):
        propagated.add((gene, ancestor, aspect))

# Save with official ontology term names
with open(output_file, "w") as out:
    out.write("gene\tGO\taspect\tGO_name\n")

    for gene, go, aspect in sorted(propagated):
        name = terms[go]["name"]
        out.write(f"{gene}\t{go}\t{aspect}\t{name}\n")

print("Direct gene-GO associations:", len(direct))
print("Propagated gene-GO associations:", len(propagated))
print("Unique genes:", len(set(x[0] for x in propagated)))
print("Unique GO terms:", len(set(x[1] for x in propagated)))
print("Output:", output_file)
