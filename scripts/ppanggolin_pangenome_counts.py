"""Report pangenome counts used to distinguish legitimate empty outputs.

PPanGGOLiN 1.2.105 has several valid success paths that intentionally write no
per-feature files:

* ``ppanggolin write --spots`` only writes ``spots.tsv`` and
  ``summarize_spots.tsv`` when the pangenome has at least one spot.
* ``ppanggolin draw --spots all`` draws only spots with more than one unique
  RGP synteny (``len(spot.get_uniq_ordered_set()) > 1``); a pangenome with
  zero spots, singleton spots, or only identical RGP configurations therefore
  produces zero ``spot_*.html`` files.
* ``ppanggolin msa --partition core`` creates ``msa_core_protein`` even when
  ``getFamiliesToWrite`` finds zero core families.  The rule command does not
  pass ``--single_copy`` (default false in the 1.2.105 CLI), so the core
  selection is every family present in all organisms.

The hardened rule shells use this helper only when the expected files are
absent, so a genuine zero-result run is accepted while a missing-output
failure for a non-empty pangenome still fails closed.

The helper reads the PPanGGOLiN HDF5 tables directly through pytables (a
PPanGGOLiN dependency) and mirrors the upstream selection logic in
PPanGGOLiN 1.2.105 (formats/readBinaries.py, region.py, figures/draw_spot.py,
formats/writeMSA.py).
"""

import argparse
import sys
from collections import defaultdict

try:
    import tables
except ImportError:  # pragma: no cover - exercised only without env
    sys.stderr.write(
        "ERROR: ppanggolin_pangenome_counts.py requires pytables (tables), "
        "which is included in the PPanGGOLiN environment\n"
    )
    sys.exit(1)


def _text(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _table(h5, path):
    try:
        return h5.get_node(path)
    except tables.NoSuchNodeError as exc:
        raise ValueError("missing pangenome table: " + path) from exc


def _rows(table, chunk=20000):
    """Iterate table rows in chunks, matching upstream's memory-bounded reader."""
    for start in range(0, table.nrows, chunk):
        stop = min(start + chunk, table.nrows)
        for row in table.read(start=start, stop=stop):
            yield row


def _gene_info(h5):
    """Return gene -> (organism, position) from /annotations/genes."""
    info = {}
    for row in _rows(_table(h5, "/annotations/genes")):
        gene = _text(row["gene"]["ID"])
        info[gene] = (_text(row["organism"]), int(row["gene"]["position"]))
    return info


def count_spots(h5):
    """Count distinct spots in /spots (zero is valid)."""
    spots = set()
    for row in _rows(_table(h5, "/spots")):
        spots.add(int(row["spot"]))
    return len(spots)


def count_drawable_spots(h5):
    """Count spots selected by ``draw --spots all``.

    Upstream groups RGPs in a spot by identical (or reversed) gene-family
    order, then draws only spots with more than one unique ordered set.
    """
    spot_rgps = defaultdict(list)
    for row in _rows(_table(h5, "/spots")):
        spot_rgps[int(row["spot"])].append(_text(row["RGP"]))
    if not spot_rgps:
        return 0

    rgp_genes = defaultdict(list)
    for row in _rows(_table(h5, "/RGP")):
        rgp_genes[_text(row["RGP"])].append(_text(row["gene"]))
    gene_info = _gene_info(h5)

    family_by_gene = {}
    for row in _rows(_table(h5, "/geneFamilies")):
        family_by_gene[_text(row["gene"])] = _text(row["geneFam"])

    def synteny(rgp):
        genes = rgp_genes.get(rgp)
        if not genes:
            raise ValueError("RGP has no genes in /RGP: " + rgp)
        ordered = []
        for gene in genes:
            if gene not in gene_info:
                raise ValueError("gene missing from /annotations/genes: " + gene)
            if gene not in family_by_gene:
                raise ValueError("gene missing from /geneFamilies: " + gene)
            ordered.append((gene_info[gene][1], gene, family_by_gene[gene]))
        ordered.sort(key=lambda item: item[0])
        return tuple(item[2] for item in ordered)

    drawable = 0
    for rgps in spot_rgps.values():
        representatives = []
        for rgp in rgps:
            seq = synteny(rgp)
            if not any(seq == rep or seq == rep[::-1] for rep in representatives):
                representatives.append(seq)
        if len(representatives) > 1:
            drawable += 1
    return drawable


def count_core_families(h5):
    """Count families selected by ``msa --partition core``.

    The 1.2.105 ``ppanggolin msa`` CLI defaults ``--single_copy`` to false, so
    upstream ``getFamiliesToWrite`` selects every family present in all
    organisms without a duplication filter.
    """
    gene_org = {}
    organisms = set()
    for row in _rows(_table(h5, "/annotations/genes")):
        gene = _text(row["gene"]["ID"])
        org = _text(row["organism"])
        gene_org[gene] = org
        organisms.add(org)

    nb_org = len(organisms)
    if nb_org == 0:
        return 0

    family_organisms = defaultdict(set)
    for row in _rows(_table(h5, "/geneFamilies")):
        gene = _text(row["gene"])
        family = _text(row["geneFam"])
        if gene not in gene_org:
            raise ValueError("gene missing from /annotations/genes: " + gene)
        family_organisms[family].add(gene_org[gene])

    return sum(1 for fam_orgs in family_organisms.values() if len(fam_orgs) == nb_org)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Count PPanGGOLiN pangenome features for empty-output guards")
    parser.add_argument("mode", choices=("spots", "drawable-spots", "core-families"))
    parser.add_argument("pangenome", help="pangenome.h5 path")
    args = parser.parse_args(argv)

    try:
        with tables.open_file(args.pangenome, mode="r") as h5:
            if args.mode == "spots":
                value = count_spots(h5)
            elif args.mode == "drawable-spots":
                value = count_drawable_spots(h5)
            else:
                value = count_core_families(h5)
    except Exception as exc:  # fail closed and let the rule log the reason
        sys.stderr.write("ERROR: ppanggolin_pangenome_counts.py {} failed: {}\n".format(
            args.mode, exc))
        return 1
    print(value)
    return 0


if __name__ == "__main__":
    sys.exit(main())
