"""A fix for pyham 1.2.0's level of a HOG that holds a duplication at its own level.

pyham gives an orthologGroup the genome of the last common ancestor (MRCA) of its children, or the parent
of the one genome they all share. A duplication among the children gets the genome one level above its
copies' MRCA. When the copies span the children's MRCA, that genome is above the HOG: pyham then inserts a
HOG for the duplication as a child of the HOG and fills the "missing levels" between the two with
taxonomy.get_path_up(), which never meets the HOG and runs to the root of the tree. The result is a
phantom gene in every ancestral genome from there to the root, lost on every side branch.
FastOMA writes such HOGs (a duplication at the top, TaxRange one level above the copies' MRCA), and
re-rooting makes more of them (pipeline/02_hogs_ancestral_genomes/orthoxml_reroot.py: the strays that put the HOG above its
duplication are gone).

The fix: a HOG is at least at the genome of every duplication among its children, as pyham already does
when all its children share one genome. Nothing else changes.

    from pyham_fix import patch_pyham
    patch_pyham()          # before pyham.Ham(...)
"""
from __future__ import annotations


def patch_pyham() -> bool:
    """Patch pyham.ham.Ham in place (once); returns True if it is patched."""
    from pyham.ham import Ham
    if getattr(Ham, "_eukfig_duplication_fix", False):
        return True
    original = Ham._get_ancestral_genome_by_mrca_of_hog_children_genomes

    def by_children(self, hog):
        genome = original(self, hog)
        for child in hog.children:
            dup = child.arose_by_duplication
            if dup is False or dup is None or dup.MRCA is None or dup.MRCA is genome:
                continue
            if dup.MRCA.taxon in genome.taxon.get_ancestors():   # the duplication is above the HOG: lift the HOG
                genome = dup.MRCA
        return genome

    Ham._get_ancestral_genome_by_mrca_of_hog_children_genomes = by_children
    Ham._eukfig_duplication_fix = True
    return True
