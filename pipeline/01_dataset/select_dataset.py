#!/usr/bin/env python
"""The filtered dataset of 1,330 proteomes: the parameters and calls of the selection (condensed from the notebook it
was run in), with EukFiltering of euk_filtering.py.

    python select_dataset.py <collection folder/> <new output folder/> <OMA LUCA.h5>

select_by_taxa ranks proteomes by OMArk quality (the mean of % markers not missing and % proteins not fragmented) and
keeps, with caps [100, 10, 5, 2] on [phylum, class, order, genus]: the best proteome per species and the 2 best species
per genus, then at most 10 proteomes per order and 100 per class (each cap limits the rank below it; the 5 is unused).
The order and class caps keep the first proteomes in set order, so a rerun can choose others of the same taxa: the
selection used is the published table.
"""
import sys

from euk_filtering import EukFiltering

collection, out, omamerdb = sys.argv[1:4]
TAG = "newdb2_wHplus30_p200c10o5g2"      # the dataset's name; its "p200" is not the cap used
TAXA, CAPS = ["phylum", "class", "order", "genus"], [100, 10, 5, 2]
# always kept (NCBI taxids): unicellular relatives of animals, early-branching animals, model species
INCLUDE = [
    "946362", "192875", "470921", "1932427", "98351",
    # Salpingoeca rosetta, Capsaspora owczarzaki, Creolimax fragrantissima, Ichthyosporea sp., Corallochytrium limacisporum
    "9606", "8032", "10116", "3702", "4932", "7227", "10090", "6239", "7955",      # model species
    "2744139", "134558", "2006545", "2006546", "2006709", "4881", "39843", "749232", "749231", "42893", "1993908",
    "691883", "1928486", "459534", "81824",                     # other unicellular holozoans, nucleariids
    "45351", "400682", "10228", "27923", "3055",                # Nematostella, Amphimedon, Trichoplax, Mnemiopsis, Chlamydomonas
]

f = EukFiltering(collection, create_new=True)
f.update_filtered_indexes(set(EukFiltering.select_by_taxa(f.filtered_df, TAXA, CAPS)))
f.include_extra(INCLUDE)
f.generate_filtered_dataset(tag=TAG, filter_function=None, euk_inp_prefix=out, write_out=True, omamerdb_path=omamerdb)
