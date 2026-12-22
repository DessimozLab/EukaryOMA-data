"""EukFiltering: the filtered dataset of EukaryOMA, from the proteome collection and its OMArk results.

The class as used for the paper (utils/toolbox.py of the EukaryOMA curation code, commit d1fcbd0), on its own. Run by
select_dataset.py. The collection folder holds species_list.csv (proteome, OMArk .sum file, identifier, NCBI taxid;
paths relative to the folder) and the files it lists. Needs pandas, matplotlib and ete3 with its NCBI taxonomy.
"""
import os
import sys

import pandas as pd
from ete3 import NCBITaxa

import plot_all_results as plot_all      # OMArk's reader of its results (LGPL, see the file)

ncbi = NCBITaxa()


class EukFiltering:
    def __init__(self, DB_PATH, create_new=True, taxa_list=None,filter_data_path=None):
        # creates the object that contains all the data from the whole dataset of eukaryoma before filtering
        # params: DB_PATH is the path to the database input file
        # filter data_path is the default path with the savefile for the filtering, if opening a previous filtering
        # create_new as true will create a new database; as false, it will try to reopen a previously created db in path
        # init params
        self.db_path = DB_PATH
        self.db_file = self.db_path + 'species_list.csv'
        # params to have in any case:
        # add a default taxa_list if not given
        if not taxa_list:
            taxa_list = ['species', 'genus', 'family', 'order', 'class', 'phylum', 'kingdom']
        self.taxa_list = taxa_list

        # read db file
        proteomes, omarks, id_list, taxid = EukFiltering.read_db_file(self.db_file)  # add columns
        # list of all omark folders
        self.omark_folders = [self.db_path + os.path.dirname(x) for x in omarks]
        # important dataframes
        self.omark_df, self.cont_df = plot_all.create_df_from_results(self.omark_folders)
        self.taxid_set = set(taxid)
        # preprocess columns
        self.preprocess_columns(proteomes, omarks, id_list, taxid)
        # initialize filtered df, now as properties!
        self.filtered_indexes = [i for i in range(len(self.omark_df))]
        self.filtered_taxid_set = set(self.omark_df['Taxid'])
        if not create_new:
            # initialize from files the important DFs
            if not filter_data_path:
                filter_data_path = './saved_filter.csv'
            indexes, filenames, taxids = zip(*[x.strip().split(',') for x in open(filter_data_path)])
            indexes = list(map(int,indexes))  # remember it's int
            # check if filenames corresponds
            self.test_consistency(indexes, filenames, taxids)
            # update indexes
            self.update_filtered_indexes(indexes)

    @property
    def filtered_df(self):
        return self.omark_df.iloc[self.filtered_indexes]

    @filtered_df.setter
    def filtered_df(self,value):
        raise AttributeError('Filtered df cannot be set manually. Instead, update filtered_indexes')

    @filtered_df.deleter
    def filtered_df(self):
        self.filtered_indexes = [i for i in range(len(self.omark_df))]

    def update_filtered_taxid_indexes(self):
        # gentle correction to remove empty string in self filtered taxid set for now
        taxid_list = [x for x in self.filtered_df['Taxid'] if x != '']
        self.filtered_taxid_set = set(taxid_list)

    def update_filtered_indexes(self, new_index_set):
        # this function is used to find the intersection of indexes to filter
        # this is the only function to change filtered indexes, please!
        joint_index_list = [i for i in self.filtered_indexes if i in new_index_set]
        assert joint_index_list, 'Error! Filtering resulted in an empty dataset.'
        self.filtered_indexes = joint_index_list
        self.update_filtered_taxid_indexes()
        # save a new version of the savefile for the filtered df
        self.save_filtering()

    def save_filtering(self, save_path=''):
        # save the index, filename, and taxid of the filtered columns, so you can reopen in the future
        if not save_path:
            save_path = self.db_path + '/saved_filter.csv'
        save_filt_data = ["{},{},{}".format(k, v['Filename'], v['Taxid']) for k, v in self.filtered_df.iterrows()]
        with open(save_path,'w') as savefile:
            savefile.write('\n'.join(save_filt_data))

    def test_consistency(self, new_indexes, new_filenames, new_taxids):
        # make the test for consistency when reopening an old filtering here
        list_fn = list(self.omark_df.iloc[new_indexes]['Filename'])
        assert list_fn == list(new_filenames),'filename list not matching: {} and {}'.format(list_fn[:5],new_filenames[:5])

    def add_filtered_indexes(self, new_index_list):
        # this function is used to add more indexes, used with the INCLUDE list
        combined_indexes = list(set(self.filtered_indexes + new_index_list))
        # reset indexing
        del self.filtered_df
        self.update_filtered_indexes(combined_indexes)

    def remove_filtered_indexes(self, old_index_list):
        # this function is used to remove indexes, used with the EXCLUDE list
        # not yet implemented
        pass
        # self.update_filtered_indexes()

    def preprocess_columns(self, proteomes, omarks, id_list, taxid):
        # add column with source proteome omark folders and taxid
        self.omark_df['Source'] = id_list
        self.omark_df['Proteome'] = proteomes
        self.omark_df['Omark'] = omarks
        self.omark_df['Taxid'] = taxid
        # add column with contaminants and fragments
        self.omark_df['Contaminant_Total'] = self.omark_df['Contaminant_Partially_Mapping'] + self.omark_df['Contaminant_Fragments'] + \
                                        self.omark_df['Contaminant_Structurally_Consistent']
        self.omark_df['Fragments_Total'] = self.omark_df['Consistent_Fragments'] + self.omark_df['Inconsistent_Fragments'] + self.omark_df[
            'Contaminant_Fragments']
        self.omark_df['Partial_Mapping_Total'] = self.omark_df['Consistent_Partially_Mapping'] + self.omark_df[
            'Inconsistent_Partially_Mapping'] + self.omark_df['Contaminant_Partially_Mapping']
        # add column with closest
        closest_list = []
        for omark_path in self.omark_df['Omark']:
            this_file = self.db_path + omark_path[:-4] + '.tax'
            t_closest = open(this_file).readlines()[3].strip()
            closest_list.append(t_closest)
        self.omark_df['Closest'] = closest_list
        # add all tax classification
        taxa_data = {x: [] for x in self.taxa_list}
        for this_tid in self.omark_df['Taxid']:
            if not this_tid:
                for taxa in taxa_data:
                    taxa_data[taxa].append("")
            else:
                try:
                    lineage = ncbi.get_lineage(this_tid)
                    ranks = ncbi.get_rank(lineage)
                    names = ncbi.get_taxid_translator(lineage)
                    classification = {ranks[taxid]: names[taxid] for taxid in lineage}
                    for taxa in taxa_data:
                        taxa_data[taxa].append(classification.get(taxa, ""))
                except:
                    print(classification)
                    sys.exit()
        for taxa in self.taxa_list[::-1]:
            self.omark_df[taxa] = taxa_data[taxa]

    @staticmethod
    def read_db_file(f):
        # database content file is a csv of rel path of proteome,rel path of omark,identifier,taxid(optional)
        p, o, i, t = [], [], [], []
        with open(f) as infile:
            for line in infile:
                line = line.strip().split(',')
                p.append(line[0])
                o.append(line[1])
                i.append(line[2])
                t.append(line[3])
        return p, o, i, t

    def write_prot(self, p):
        # writes the proteomes file. TBD add the splice files
        with open(p, 'w') as protfile:
            for idx, row in self.filtered_df.iterrows():
                this_line = '{},{}\n'.format(self.db_path + row['Proteome'], row['Taxid'])
                protfile.write(this_line)

    def test_tree(self, sp_tree):
        # test for all species in leaf nodes
        leaves = set([x.name for x in sp_tree.get_leaves()])
        tax_leaf_test = [tax for tax in self.filtered_taxid_set if tax not in leaves]
        assert len(tax_leaf_test) == 0, 'not all taxa found in leaves of taxa tree: {}'.format(tax_leaf_test)

    def write_taxa_tree(self, p, resolve_tree='all', resolve_euk_root=True, resolve_filozoa=True):
        # resolve_tree allowed values are: unresolved,pori_first,cteno_first,all
        # resolve_euk_root and resolve_filozoa are passed to resolve_ncbi_tree (set both to False for the pre-2026 trees)
        # write taxa tree "species_tree.nwk" in outpath, plus a resolution report (.md) for every resolved tree
        species_tree = ncbi.get_topology(self.filtered_taxid_set, intermediate_nodes=True)  # , collapse_subspecies=True)
        self.test_tree(species_tree)
        if resolve_tree == 'unresolved':
            # save the unresolved as species_tree
            species_tree.write(outfile=p + '/species_tree.nwk', format=3)
            return
        if resolve_tree == 'cteno_first':
            to_write = [(True, 'species_tree')]
        elif resolve_tree == 'pori_first':
            to_write = [(False, 'species_tree')]
        elif resolve_tree == 'all':
            species_tree.write(outfile=p + '/UNRESOLVED_species_tree.nwk', format=3)
            to_write = [(True, 'CTENOFIRST_species_tree'), (False, 'PORIFIRST_species_tree')]
        for cteno_first, out_name in to_write:
            log = []
            res_tree = self.resolve_ncbi_tree(species_tree, cteno_first=cteno_first, resolve_euk_root=resolve_euk_root,
                                              resolve_filozoa=resolve_filozoa, log=log)
            self.test_tree(res_tree)
            res_tree.write(outfile=p + '/{}.nwk'.format(out_name), format=3)
            with open(p + '/{}.resolution_report.md'.format(out_name), 'w') as repfile:
                repfile.write(EukFiltering.format_resolution_log(log, title=out_name))

    # taxids used by resolve_ncbi_tree. new clades that are not in NCBI are created with their name as node name
    # a list gives alternative taxids (first found is used), for taxa that differ between NCBI taxonomy versions
    resolve_taxids = {'Eukaryota': '2759',
                      # Diaphoretickes
                      'Discoba': '2611352',
                      'Provora': '3004206',
                      'Hemimastigophora': '2489521',
                      'Meteora': '2913901',
                      'Glaucocystophyceae': '38254',
                      'Viridiplantae': '33090',
                      'Rhodophyta': '2763',
                      'Rhodelphea': '2598132',
                      'Picozoa': '419944',
                      'Microheliella': '1148152',
                      'Palpitomonas': '759891',
                      'Cryptophyceae': '3027',
                      'Kathablepharidacea': '339960',
                      'Haptista': '2608109',
                      'Haptophyta': '2830',
                      'Centroplasthelida': '193537',
                      'Telonemia': ['660925', '589438'],  # Telonemia, or Telonemida in older NCBI versions
                      'Sar': '2698737',
                      'Alveolata': '33630',
                      'Stramenopiles': '33634',
                      # Opimoda+
                      'Metamonada': '2611341',
                      'Ancyromonadida': '2686027',
                      'Malawimonadida': '2795258',
                      'CRuMs': '2608240',
                      'Collodictyonidae': '190322',
                      'Rigifilida': '1237875',
                      'Mantamonadidae': '1238961',
                      'Amoebozoa': '554915',
                      'Breviatea': '1401294',
                      'Apusomonadida': '2925400',
                      'Opisthokonta': '33154',
                      # Opisthokonta
                      'Fungi': '4751',
                      'Rotosphaerida': '2686024',
                      'Aphelida': ['2316435', '1498967'],  # Aphelida, or Aphelidea in older NCBI versions
                      'Opisthokonta incertae sedis': '42461',
                      'Corallochytrium': '98350',
                      'Syssomonas': '2018064',
                      'Tunicaraptor': '2977578',
                      'Txikisporidae': '2876882',
                      'Ichthyosporea': '127916',
                      'Filasterea': '2687318',
                      'Capsaspora': '192874',
                      'Pigoraptor': '2018063',
                      'Choanoflagellata': '28009',
                      # Metazoa
                      'Metazoa': '33208',
                      'Eumetazoa': '6072',
                      'Porifera': '6040',
                      'Placozoa': '10226',
                      'Ctenophora': '10197',
                      'Cnidaria': '6073',
                      'Bilateria': '33213'
                      }

    @staticmethod
    def resolve_ncbi_tree(st, cteno_first=True, resolve_euk_root=True, resolve_filozoa=True, log=None):
        """
        function to resolve the ncbi tree. st is not modified, a resolved copy is returned.
        :param cteno_first: Ctenophora sister to all other Metazoa if True, Porifera first if False
        :param resolve_euk_root: resolve the multifurcation at the root of Eukaryota following the consensus tree
                                 (Fig. 5) of Leroy, Eme, Lopez-Garcia & Moreira 2026 bioRxiv 10.64898/2026.04.08.717153
        :param resolve_filozoa: create Atreyea (Txikispora + Tunicaraptor) sister to Filasterea, and resolve Filasterea,
                                following Mitsi et al. "Metagenomics reveals a novel clade among relatives of animals"
                                (Fig. 2, topology 1). If False, Tunicaraptor stays in Teretosporea as in the old trees
        :param log: if a list is given, every change made to the tree is appended to it (see format_resolution_log)
        :return: the resolved tree
        """
        tid = EukFiltering.resolve_taxids
        if log is None:
            log = []
        t = st.copy()
        internal_names = {n.name for n in t.traverse() if not n.is_leaf()}
        # leaf lineages, used to find a taxon that has no node of its own in the tree (e.g. collapsed single-child nodes)
        leaf_lineages = {}
        for leaf in t.get_leaves():
            try:
                leaf_lineages[leaf] = set(map(str, ncbi.get_lineage(int(leaf.name))))
            except ValueError:
                leaf_lineages[leaf] = set()

        def get(name):
            # node of the taxon called name (key of resolve_taxids), None if the taxon is not in the tree
            these_tids = tid[name] if isinstance(tid[name], list) else [tid[name]]
            for this_tid in these_tids:
                found = t.search_nodes(name=this_tid)
                if found:
                    return found[0]
            these_leaves = []
            for this_tid in these_tids:
                these_leaves = [leaf for leaf, lin in leaf_lineages.items() if this_tid in lin]
                if these_leaves:
                    break
            if not these_leaves:
                return None
            mrca = these_leaves[0] if len(these_leaves) == 1 else t.get_common_ancestor(these_leaves)
            if set(mrca.get_leaves()) != set(these_leaves):
                log.append({'step': 'warning', 'action': 'not_monophyletic', 'node': name, 'parent': '', 'members': []})
                return None
            return mrca

        def make_clade(step, parent, name, members, allow_single=False):
            # create a new node called name as child of parent, and move all members (nodes) in it
            # missing members (None) are skipped. if only one member is found, no node is created (unless allow_single)
            # and the member is returned, so that it can be used as it is in the next grouping
            members = [m for m in members if m is not None]
            if not members or parent is None:
                log.append({'step': step, 'action': 'skipped_no_members', 'node': name, 'parent': '', 'members': []})
                return None
            if len(members) == 1 and not allow_single:
                log.append({'step': step, 'action': 'skipped_single_member', 'node': name, 'parent': '',
                            'members': [members[0]]})
                return members[0]
            new_node = parent.add_child(name=name, dist=1.0, support=1.0)
            new_node.add_feature("sci_name", name)
            old_parents = []
            for m in members:
                old_parents.append(m.up)
                m.detach()
                new_node.add_child(m)
            log.append({'step': step, 'action': 'new_clade', 'node': new_node, 'parent': parent,
                        'members': members, 'old_parents': old_parents})
            return new_node

        def move(step, node, new_parent):
            # move node (with all its subtree) as a child of new_parent
            if node is None or new_parent is None:
                return
            old_parent = node.up
            node.detach()
            new_parent.add_child(node)
            log.append({'step': step, 'action': 'moved', 'node': node, 'parent': new_parent,
                        'members': [node], 'old_parents': [old_parent]})

        def prune_empty(step):
            # NCBI nodes that lost all their children become leaves: remove them
            removed = True
            while removed:
                removed = False
                for leaf in t.get_leaves():
                    if leaf.name in internal_names:
                        old_parent = leaf.up
                        leaf.detach()
                        log.append({'step': step, 'action': 'removed_empty', 'node': leaf, 'parent': '',
                                    'members': [], 'old_parents': [old_parent]})
                        removed = True

        # 1. Eukaryota root
        euk = get('Eukaryota')
        if resolve_euk_root and euk is not None:
            s = 'Eukaryota root'
            # Archaeplastida: ((Glaucophyta, Chloroplastida), ((Rhodophyta, Rhodelphis), Picozoa))
            rho_rhodel = make_clade(s, euk, 'Rhodophyta_Rhodelphis', [get('Rhodophyta'), get('Rhodelphea')])
            rho_pico = make_clade(s, euk, 'Rhodophyta_Rhodelphis_Picozoa', [rho_rhodel, get('Picozoa')])
            glau_chlo = make_clade(s, euk, 'Glaucophyta_Chloroplastida', [get('Glaucocystophyceae'), get('Viridiplantae')])
            archaep = make_clade(s, euk, 'Archaeplastida', [glau_chlo, rho_pico])
            # Pancryptista: (Microheliella, (Palpitomonas, (Kathablepharidae, Cryptophyta)))
            crypto = get('Cryptophyceae')
            katab = get('Kathablepharidacea')
            if crypto is not None and katab is not None and katab.up == crypto:
                make_clade(s, crypto, 'Cryptophyta', [c for c in crypto.get_children() if c != katab])
            palp_crypto = make_clade(s, euk, 'Palpitomonas_Cryptophyceae', [get('Palpitomonas'), crypto])
            pancrypt = make_clade(s, euk, 'Pancryptista', [get('Microheliella'), palp_crypto])
            arch_pan = make_clade(s, euk, 'Archaeplastida_Pancryptista', [archaep, pancrypt])
            # Haptista+: (Centroplasthelida, (Telonemia, Haptophyta)). NCBI Haptista is split in its two children
            tel_hap = make_clade(s, euk, 'Telonemia_Haptophyta', [get('Telonemia'), get('Haptophyta')])
            hapt_plus = make_clade(s, euk, 'Haptista_plus', [get('Centroplasthelida'), tel_hap])
            # SAR: (Rhizaria, (Alveolata, Stramenopiles))
            sar = get('Sar')
            if sar is not None:
                make_clade(s, sar, 'Halvaria', [get('Alveolata'), get('Stramenopiles')])
            hapt_sar = make_clade(s, euk, 'Haptista_plus_SAR', [hapt_plus, sar])
            diaph_core = make_clade(s, euk, 'Diaphoretickes_core', [arch_pan, hapt_sar])
            # Disparia/Promethea: (Provora, (Hemimastigophora, Meteora)), sister to the rest of Diaphoretickes
            hem_met = make_clade(s, euk, 'Hemimastigophora_Meteora', [get('Hemimastigophora'), get('Meteora')])
            disparia = make_clade(s, euk, 'Disparia', [get('Provora'), hem_met])
            diaph = make_clade(s, euk, 'Diaphoretickes', [disparia, diaph_core])
            # Diphoda+: (Discoba, Diaphoretickes)
            diphoda = make_clade(s, euk, 'Diphoda_plus', [get('Discoba'), diaph])
            # Opimoda+: (Metamonada, (Glissogyra, (CRuMs, Amorphea)))
            glisso = make_clade(s, euk, 'Glissogyra', [get('Ancyromonadida'), get('Malawimonadida')])
            crums = get('CRuMs')
            if crums is not None and get('Mantamonadidae') is not None:
                # CRuMs: (Mantamonas, (Collodictyonidae, Rigifilida))
                make_clade(s, crums, 'Collodictyonidae_Rigifilida', [get('Collodictyonidae'), get('Rigifilida')])
            brev_apu = make_clade(s, euk, 'Breviatea_Apusomonadida', [get('Breviatea'), get('Apusomonadida')])
            obazoa = make_clade(s, euk, 'Obazoa', [get('Opisthokonta'), brev_apu])
            amorph = make_clade(s, euk, 'Amorphea', [get('Amoebozoa'), obazoa])
            crums_amorph = make_clade(s, euk, 'CRuMs_Amorphea', [crums, amorph])
            opimoda = make_clade(s, euk, 'Opimoda', [glisso, crums_amorph])
            opimoda_plus = make_clade(s, euk, 'Opimoda_plus', [get('Metamonada'), opimoda])
            prune_empty(s)
            # anything else still attached to the root is reported (it stays as a multifurcation at the root)
            for c in euk.get_children():
                if c not in (diphoda, opimoda_plus):
                    log.append({'step': s, 'action': 'unplaced', 'node': c, 'parent': euk, 'members': [c]})

        # 2. Opisthokonta: Holomycota and Holozoa
        opi = get('Opisthokonta')
        if opi is not None:
            s = 'Opisthokonta'
            opispo = make_clade(s, opi, 'Opisthosporidia', [get('Aphelida'), get('Fungi')])
            holomyc = make_clade(s, opi, 'Holomycota', [get('Rotosphaerida'), opispo])
            if resolve_filozoa:
                # Teretosporea: (Pluriformea (Corallochytrium, Syssomonas), Ichthyosporea)
                pluri = make_clade(s, opi, 'Pluriformea', [get('Corallochytrium'), get('Syssomonas')])
                teretos = make_clade(s, opi, 'Teretosporea', [pluri, get('Ichthyosporea')])
                # Atreyea: (Txikispora, Tunicaraptor), sister to Filasterea: (Ministeria, (Capsaspora, Pigoraptor))
                atreyea = make_clade(s, opi, 'Atreyea', [get('Txikisporidae'), get('Tunicaraptor')], allow_single=True)
                filast = get('Filasterea')
                if filast is not None:
                    make_clade(s, filast, 'Capsaspora_Pigoraptor', [get('Capsaspora'), get('Pigoraptor')])
                fil_atr = make_clade(s, opi, 'Filasterea_Atreyea', [filast, atreyea])
            else:
                # old version: Opisthokonta incertae sedis (Corallochytrium, Syssomonas, Tunicaraptor) in Teretosporea
                teretos = make_clade(s, opi, 'Teretosporea', [get('Opisthokonta incertae sedis'), get('Ichthyosporea')])
                fil_atr = get('Filasterea')
            choanoz = make_clade(s, opi, 'Choanozoa', [get('Choanoflagellata'), get('Metazoa')])
            filoz = make_clade(s, opi, 'Filozoa', [fil_atr, choanoz])
            holozoa = make_clade(s, opi, 'Holozoa', [teretos, filoz])
            prune_empty(s)
            for c in opi.get_children():
                if c not in (holomyc, holozoa):
                    log.append({'step': s, 'action': 'unplaced', 'node': c, 'parent': opi, 'members': [c]})

        # 3. Metazoa
        meta = get('Metazoa')
        eumeta = get('Eumetazoa')
        if meta is not None and eumeta is not None:
            s = 'Metazoa'
            # Parahoxozoa: (Placozoa, Planulozoa (Cnidaria, Bilateria))
            planuloz = make_clade(s, eumeta, 'Planulozoa', [get('Cnidaria'), get('Bilateria')])
            make_clade(s, eumeta, 'Parahoxozoa', [get('Placozoa'), planuloz])
            if cteno_first:
                # FOR CTENOPHORA FIRST, swap Porifera and Ctenophora (Porifera ends in the node named Eumetazoa)
                move(s + ' (cteno_first)', get('Porifera'), eumeta)
                move(s + ' (cteno_first)', get('Ctenophora'), meta)
        return t

    @staticmethod
    def format_resolution_log(log, title='resolved tree'):
        # markdown report of all the changes made by resolve_ncbi_tree, to check them manually
        def nm(node):
            if node is None or node == '':
                return '-'
            if isinstance(node, str):
                return node
            try:
                sci = ncbi.get_taxid_translator([int(node.name)]).get(int(node.name), '?')
                return '{} ({})'.format(sci, node.name)
            except ValueError:
                return '**{}** (new)'.format(node.name)

        def n_leaves(node):
            return len(node) if not isinstance(node, str) else 0

        lines = ['# Resolution report: {}'.format(title), '',
                 'Every change applied by `EukFiltering.resolve_ncbi_tree` to the NCBI topology, in order.',
                 'New clades (not in NCBI) are in bold. Leaves = number of species below the node at the end.', '']
        current = None
        for i, e in enumerate(log, 1):
            if e['step'] != current:
                current = e['step']
                lines += ['', '## {}'.format(current), '',
                          '| # | action | node | new parent | members (leaves) [old parent] |',
                          '|---|---|---|---|---|']
            old = e.get('old_parents', [None] * len(e['members']))
            mem = '<br>'.join('{} ({}) [{}]'.format(nm(m), n_leaves(m), nm(o)) for m, o in zip(e['members'], old))
            lines.append('| {} | {} | {} | {} | {} |'.format(i, e['action'], nm(e['node']), nm(e['parent']), mem))
        return '\n'.join(lines) + '\n'

    def generate_filtered_dataset(self, tag, euk_inp_prefix, filter_function='basic_filter', write_out=True, overwrite_filter=False, overwrite_out=False,omamerdb_path=None,sp_tree=None,resolve_tree="all",resolve_euk_root=True,resolve_filozoa=True):
        """
        this function creates a filtering of the omark dataframe, and writes in a folder to generate an eukaryoma input
        :param tag: the name of this dataset
        :param euk_inp_prefix: the output folder for this dataset
        :param filter_function: a def containing how to filter the dataset. input is the dataframe, output is the index positions to keep
        :param write_out: after filtering, it will write the output to a folder where it can be used to create an eukaryoma input
        :param overwrite_filter: if another filtering is detected, it will overwrite the previous one instead of giving error
        :param overwrite_out: if another output folder is detected, it will be deleted and regenerated only if True
        :param omamerdb_path: if given, it will create a soft link to this file in the eukaryoma input folder
        :param sp_tree: if given, the species tree will not be regenerated but copied from here
        :param resolve_tree: allowed values are "cteno_first" to generate a resolved tree with ctenophore first
                            "pori_first" to generate a resolved tree with porifera fist
                            "unresolved" to keep the NCBI tree
                            "all" to generate all trees and save them all in the folder (need to change the name manually for fastoma)
                            every resolved tree comes with a <tree name>.resolution_report.md listing all the changes
        :param resolve_euk_root: if True (default), resolved trees also have the root of Eukaryota resolved (Leroy et al. 2026)
        :param resolve_filozoa: if True (default), resolved trees have Atreyea sister to Filasterea (Mitsi et al.)
                            set both to False to get the same resolved trees as before release v0.1-pre-euk-root-resolution
        :return:
        """
        # filter the omark df if given a filter function
        if filter_function:
            # use basic filter if str
            if filter_function == 'basic_filter':
                filter_function = EukFiltering.basic_filter
            # if already filtered, check the overwrite_filter parameter
            if not self.check_unfiltered():
                if not overwrite_filter:
                    raise AttributeError('previous filtering found, rerun with overwrite true')
                else:
                    del(self.filtered_df)

            # run the filtering
            filtered_indexes = filter_function(self.omark_df)
            self.update_filtered_indexes(filtered_indexes)

        # write the output to generate eukaryoma input
        if write_out:
            # check for overwrite first
            if os.path.exists(euk_inp_prefix):
                if overwrite_out:
                    os.system('mv {0} DELETED_{0}'.format(euk_inp_prefix))
                else:
                    raise FileExistsError('I am not overwriting that output folder... unless you ask me to!')
            # create output folder
            os.mkdir(euk_inp_prefix)
            # save the omark
            self.filtered_df.to_csv(euk_inp_prefix + '/filtered_df_saved_{}.csv'.format(tag))
            # and create eukaryoma input files
            # proteomes.txt is a csv that has fasta,taxid,splicefile(for now ignored)
            self.write_prot(euk_inp_prefix + '/proteomes.txt')
            # omamerdb is a link to the omamer db path
            if omamerdb_path:
                os.system('ln -sf ' + omamerdb_path + ' ' + euk_inp_prefix + '/omamerdb.h5')
            # species_tree.nwk is the tree of all
            if not sp_tree:
                # compute tree from taxids
                assert resolve_tree in ['all','cteno_first','pori_first','unresolved'], 'invalid value for resolve_tree: {}'.format(resolve_tree)
                self.write_taxa_tree(euk_inp_prefix, resolve_tree, resolve_euk_root, resolve_filozoa)
            else:
                os.system('cp {} {}'.format(sp_tree, euk_inp_prefix + '/species_tree.nwk'))
            # save file to reopen in case
            self.save_filtering()
            # save report
            with open(euk_inp_prefix + '/filter_report.tsv', 'w') as repfile:
                repfile.write('\n'.join([self.report_header(),
                                         self.report_string(self.taxa_coverage_report(filtered_df=False),tag='full'),
                                         self.report_string(self.taxa_coverage_report(),tag='filtered')]))

    # test omark filters
    def taxa_coverage_report(self, filtered_df=True):
        # now there is a parameter to do it on the filtered or full db dataframe
        if filtered_df:
            taxa_groups = {taxa: len(set(self.filtered_df[taxa])) for taxa in self.taxa_list}
            # add total
            taxa_groups['total'] = len(self.filtered_df)
        else:
            taxa_groups = {taxa: len(set(self.omark_df[taxa])) for taxa in self.taxa_list}
            # add total
            taxa_groups['total'] = len(self.omark_df)
        return taxa_groups

    def report_header(self):
        cols = ['ID', 'total', 'species', 'genus', 'family', 'order', 'class', 'phylum', 'kingdom']
        return "\t".join(["{:^7}".format(x) for x in cols])

    def report_string(self, d, tag='AAA'):
        cols = ['ID', 'total', 'species', 'genus', 'family', 'order', 'class', 'phylum', 'kingdom']
        return "\t".join(["{:^7}".format(tag)] + ["{:^7}".format(d[x]) for x in cols[1:]])

    def print_report(self, all=True):
        print(self.report_header())
        if all:
            print(self.report_string(self.taxa_coverage_report(filtered_df=False),tag='full'))
        print(self.report_string(self.taxa_coverage_report(),tag='filt.'))

    @staticmethod
    def basic_filter(df):
        # basic filtering of the dataset
        pnf = EukFiltering.prot_num_filter(df, 80000)
        mf = EukFiltering.missing_filter(df, 80)
        cf = EukFiltering.contami_filter(df, 0)
        ff = EukFiltering.fragments_filter(df, 30)
        tf = EukFiltering.taxonomy_filter(df, 'family')
        return set.intersection(pnf, mf, cf, ff, tf)

    @staticmethod
    def prot_num_filter(df, thr=100000):
        return set(df.index[df['Protein_number'] < thr])

    @staticmethod
    def missing_filter(df, thr=90):
        return set(df.index[df['Missing'] < thr])

    @staticmethod
    def contami_filter(df, thr=0):
        return set(df.index[df['Contaminant_Total'] <= thr])

    @staticmethod
    def fragments_filter(df, thr=40):
        return set(df.index[df['Fragments_Total'] < thr])

    @staticmethod
    def taxonomy_filter(df, taxa):
        return set(df.index[df[taxa] != ""])

    def check_unfiltered(self):
        # check if unfiltered by checking index length to omark_df
        return len(self.filtered_indexes) == len(self.omark_df)

    # select functions
    @staticmethod
    def omark_quality_score(s):
        # the score is in 2 equal parts from 1: non-missing; 2: non fragments+partial
        # return score of series
        out_scores = []
        wm = 0.5
        wf = 0.5
        this_score = (100 - s['Missing']) * wm + (100 - (s['Fragments_Total'] + s['Partial_Mapping_Total'])) * wf
        return this_score

    @staticmethod
    def select_best_species(part_df, max_hits=1, sp_filter=True):
        # return index name of selected species
        # max_hits is returning the best x hits
        # sp_filter is on when you want to take only 1 identical species name (or taxid? TBD)
        idx_list = []
        # if single, return list of length 1 with its "name"
        if isinstance(part_df, pd.Series):
            return [part_df.name]
        # if multiple
        best_hits = []
        sp_set = set()
        ordered_hits = sorted([(EukFiltering.omark_quality_score(row), idx) for idx, row in part_df.iterrows()], reverse=True)
        i = 0
        while len(best_hits) < max_hits and i < len(ordered_hits):
            # remember only one per exact species name if the filter is on
            this_score, this_idx = ordered_hits[i]
            if sp_filter:
                if part_df.loc[this_idx]['species'] in sp_set:
                    i += 1
                    continue
            best_hits.append(this_idx)
            sp_set.add(part_df.loc[this_idx]['species'])
            i += 1
        return best_hits

    @staticmethod
    def select_by_taxa(df, tax, mh=1, upper_lim=None):
        """
        this is the complicated function to select by taxonomy. more documentation later.
        :param df:
        :param tax:
        :param mh:
        :param upper_lim:
        :return:
        """
        # return list of taxids that match the taxa selection
        # v1.1, now the input can be a list of taxonomic filters, recursively selected to increase spread
        idx_list = []
        if type(tax) == list:
            new_tax = tax[1] if len(tax) == 2 else tax[1:]
            new_lim = mh[1] if len(mh) == 2 else mh[1:]
            this_tax = tax[0]  # the taxonomic level
            this_lim = mh[0]
            for t in set(df[this_tax]):  # for every taxa in this taxonomic level
                this_t_sel = EukFiltering.select_by_taxa(df.loc[df[this_tax] == t], new_tax, mh=new_lim, upper_lim=this_lim)
                idx_list += this_t_sel[:upper_lim]
        else:
            for t in set(df[tax]):
                this_t_sel = EukFiltering.select_best_species(df.loc[df[tax] == t], max_hits=mh)
                idx_list += this_t_sel
        return idx_list

    def include_extra(self, include_list):
        # add extra proteomes if we really want to include them from taxid
        idx2add = []
        for tax2include in include_list:
            if tax2include not in self.filtered_taxid_set:
                this_tid_df = self.omark_df.loc[self.omark_df['Taxid'] == tax2include]
                assert len(this_tid_df)>0, 'taxa not found in omark df {}'.format(tax2include)
                best_idx = EukFiltering.select_best_species(this_tid_df)
                idx2add += best_idx
        self.add_filtered_indexes(idx2add)

    def exclude_extra(self, exclude_list):
        # not yet implemented
        pass

    def generate_showcase_tree(self, screen_print=True, outpath=None,resolve_tree=True):
        """
        function to return a showcase tree where we can see the number of proteomes per taxonomy summarized
        :return:
        """
        multi_phyl_list = []
        for idx, row in self.filtered_df.iterrows():
            if row['phylum']:
                multi_phyl_list.append(row['phylum'])
            elif row['class']:
                multi_phyl_list.append(row['class'])
            elif row['order']:
                multi_phyl_list.append(row['order'])
            elif row['family']:
                multi_phyl_list.append(row['family'])
            elif row['genus']:
                multi_phyl_list.append(row['genus'])
        multi_phyl_dict = ncbi.get_name_translator(set(multi_phyl_list))
        # print(multi_phyl_dict)
        multi_phyl_source = [x for j in multi_phyl_dict.values() for x in j]
        rev_dict = {}
        for k, v in multi_phyl_dict.items():
            for t in v:
                rev_dict[str(t)] = k

        sc_tree = ncbi.get_topology(multi_phyl_source)
        # resolve the tree if needed:
        if resolve_tree:
            sc_tree = self.resolve_ncbi_tree(sc_tree,cteno_first=True)
        #IMPORTANT! CHECK IF TAXA LIST HAS TO START FROM 1 or NOT
        joined_taxa_list = [x for y in self.taxa_list[1:-1] for x in self.filtered_df[y]]
        for leaf in sc_tree:
            if leaf.is_leaf():
                count = sum([1 for x in joined_taxa_list if x == rev_dict[leaf.name]])
                leaf.add_feature('proteomes', count)

        if screen_print:
            print(sc_tree.get_ascii(attributes=['sci_name', 'proteomes']))
        if outpath:
            sc_tree.write(outfile=outpath, features=["sci_name", 'proteomes'],
                          format=3)

    def generate_species_table(self, screen_print=True, outpath=None):
        """
        function to return the table of species divided in groups per taxonomy summarized
        :return:
        """
        multi_phyl_dict = {}
        for idx, row in self.filtered_df.iterrows():
            if row['phylum']:
                multi_phyl_dict['p_'+row['phylum']] = multi_phyl_dict.get('p_'+row['phylum'],[]) + [(row['species'],row['Taxid'])]
            elif row['class']:
                multi_phyl_dict['c_'+row['class']] = multi_phyl_dict.get('c_'+row['class'],[]) + [(row['species'],row['Taxid'])]
            elif row['order']:
                multi_phyl_dict['o_'+row['order']] = multi_phyl_dict.get('o_'+row['order'],[]) + [(row['species'],row['Taxid'])]
            elif row['family']:
                multi_phyl_dict['f_'+row['family']] = multi_phyl_dict.get('f_'+row['family'],[]) + [(row['species'],row['Taxid'])]
            elif row['genus']:
                multi_phyl_dict['g_'+row['genus']] = multi_phyl_dict.get('g_'+row['genus'],[]) + [(row['species'],row['Taxid'])]
            else:
                multi_phyl_dict['unclassified'] = multi_phyl_dict.get('unclassified', []) + [(row['species'],row['Taxid'])]

        # create output table:
        taxa_df = pd.DataFrame(
            [
                {'taxa': k, 'species': v[0], 'taxid': v[1]}
                for k, lst in multi_phyl_dict.items()
                for v in lst
            ]
        )

        if screen_print:
            print(taxa_df.to_string(index=False))
        if outpath:
            taxa_df.to_csv(outpath, index=False)
