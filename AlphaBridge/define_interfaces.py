import os
import sys
import json
import pandas as pd
import networkx as nx
import numpy as np

from src.module.confidence_contact_matrix import CCM_AF3
from src.module.alingment_utils import compare_protein_seq
from src.module.domain_clustering import domain_clustering, plot_separate_matrix, plot_combination_matrix
from src.module.parsers import MMCIFPARSER, HSSPPARSER, alphafold_msa
from src.module.interface_identification import interface_identification
from src.module.ribbon_diagram import RIBBON_DIAGRAM
from src.module.output import OUTPUT
from src.network.network_int import INTERACTIVE_NETWORK

import argparse

working_dir = os.path.dirname(os.path.realpath(__file__))

choices = [1,2,3,4,5]

def parse_args():
    parser = argparse.ArgumentParser()

    if len(sys.argv)==1:
        parser.print_help()
        parser.exit()

    parser.add_argument('-i', dest='in_dir', default='',
                        help='path to a directory where input folder are stored')

    parser.add_argument('-c', dest='config_dir', default='',
                        help='path to a directory where input folder are stored')

    parser.add_argument('-s','--sample',type=str, dest='sample', choices= [str(num) for num in choices], default= '1',
                        help='define which diffusion sample to use. Options: 1,2,3,4,5, all. Default: 1')

    parser.add_argument('-m','--mode', dest='mode', choices=['AF3', 'AF2', 'ColabFold'] , default='AF3',
                        help='output from different AlphaFold Version. Options: AF3, AF2, ColabFold')

    parser.add_argument('-p','--plotting', dest='plot', action='store_true',
                        help='plotting the alphabridge diagram. Default: False')

    # NEW: Distance-only mode parameters
    parser.add_argument('--score_mode', dest='score_mode', choices=['default', 'distance_only'],
                        default='default', help='default=original, distance_only=geometry only')

    parser.add_argument('--distance_cutoff', dest='distance_cutoff', type=float, default=8.0,
                        help='Distance cutoff in Angstroms for distance_only mode')

    parser.add_argument('--use_domain_clustering', dest='use_domain_clustering', action='store_true',
                        help='Enable Leiden clustering (slow). Default: False (use chains directly)')

    args = parser.parse_args()
    return args


def define_interfaces(in_dir, outdir, mode, sample, plotting=False, score_mode='default',
                       distance_cutoff=8.0, use_domain_clustering=False):

    sample = int(sample) - 1

    if mode == 'AF3':
        FEATURE_OBJECT = CCM_AF3(in_dir, sample)
        feature_path, structure_path, job_request_path, summary_request_path, alphafold_dialect = FEATURE_OBJECT.extract_feature_filepath()
        chain_info_dict, sequence_info_dict = FEATURE_OBJECT.extract_chain_info_dict()
        job_id_name = FEATURE_OBJECT.extract_job_id_name(job_request_path, alphafold_dialect)
    else:
        raise NotImplementedError("Output from AF2 or ColabFold not implemented yet")

    # Extract matrices (NEW: with score_mode parameter)
    matrix_dict = FEATURE_OBJECT.extract_matrix_dict(score_mode=score_mode, distance_cutoff=distance_cutoff)
    contact_matrix = matrix_dict['contact_matrix']
    confidence_matrix = matrix_dict['pae_plddt']
    iptm = matrix_dict['iptm']
    chain_pair_iptm_matrix = matrix_dict['chain_pair_iptm']

    # Domain clustering OR simple chain clustering
    if use_domain_clustering:
        # ORIGINAL: Run full Leiden clustering
        coevolutionary_domains, coevolutionary_cluster_dict, entity_region_dict = domain_clustering(
            matrix_dict,
            sequence_info_dict,
            alphafold_version=mode,
            outdir=outdir,
            plotting=plotting  # Generates all plots automatically
        ).run_domain_clustering()
    else:
        # NEW: Skip expensive clustering, use chains directly
        print("[INFO] Skipping domain clustering - using chain labels directly")

        chain_labels = sequence_info_dict['label_asym_id']
        chain_lengths = sequence_info_dict['length']

        # Create single cluster with all chains
        overlap_complex = {}
        entity_region_dict = {}
        start = 0
        for chain_id, length in zip(chain_labels, chain_lengths):
            overlap_complex[chain_id] = [(start, start + length - 1)]
            entity_region_dict[chain_id] = (start, start + length - 1)
            start += length

        coevolutionary_cluster_dict = {
            'all_chains_cluster': {'overlap_complex': overlap_complex}
        }
        coevolutionary_domains = ['all_chains_cluster']

        # Generate plots manually (preserve original plotting behavior)
        if plotting:
            print("[INFO] Generating matrix plots...")
            plot_separate_matrix(matrix_dict, sequence_info_dict, outdir)

            # Create simple cluster array for combination plot
            residue_labels = []
            for chain_id, length in zip(chain_labels, chain_lengths):
                residue_labels.extend([chain_labels.index(chain_id)] * length)
            coevolutionary_domains_array = np.array(residue_labels)
            interacting_mask_cluster = np.full(len(residue_labels), False)

            plot_combination_matrix(
                coevolutionary_domains_array,
                matrix_dict['masked_confidence_matrix'],
                matrix_dict['masked_contact_matrix'],
                interacting_mask_cluster,
                sequence_info_dict,
                outdir,
                mode
            )

    # Set thresholds based on mode
    if score_mode == 'distance_only':
        contact_threshold_list = [5.0, 6.0, 7.0, 8.0]
        plot_thresholds = [5.0, 6.0, 7.0, 8.0]  # NEW: distance-based
    else:
        elements = np.linspace(0.4, 1, 61).tolist()
        contact_threshold_list = [round(x, 3) for x in elements]
        plot_thresholds = [0.5, 0.75, 0.9]  # ORIGINAL

    # Extract interfaces (same as original)
    interactions_list = []
    for contact_threshold in contact_threshold_list:
        INTERFACE_IDENTIFICATION = interface_identification(
            coevolutionary_cluster_dict,
            entity_region_dict,
            chain_info_dict,
            sequence_info_dict,
            iptm,
            chain_pair_iptm_matrix,
            confidence_matrix,
            contact_matrix,
            contact_threshold,
            score_mode=score_mode  # NEW: pass score_mode
        )

        interactions_dict = INTERFACE_IDENTIFICATION.extract_interfaces()
        interactions_list.append(interactions_dict)

        biomolecule_interface_dict = INTERFACE_IDENTIFICATION.map_info_interfaces(interactions_dict)

        # Plot ribbons at selected thresholds (adapted from original)
        if contact_threshold in plot_thresholds and plotting == True:
            ribbon_diagram = RIBBON_DIAGRAM(
                interactions_dict,
                biomolecule_interface_dict,
                chain_info_dict,
                contact_threshold,
                outdir=outdir,
                boolean_modified_non_poly_length=True
            )
            ribbon_diagram.plot_ribbon_diagram()


    # Generate outputs (same as original)
    structure_score_dict = INTERFACE_IDENTIFICATION.get_structure_score_dict(chain_info_dict, job_id_name)
    alphabridge_dict = OUTPUT(structure_score_dict, interactions_list).get_alphabridge_dict()
    network_info = INTERACTIVE_NETWORK(alphabridge_dict).get_network_info(
        sequence_info_dict['label_asym_id'],
        contact_threshold_list  # ← Pass the actual thresholds!
    )

    print("\n[DEBUG] interactions_list structure:")
    for i, interactions in enumerate(interactions_list):
        threshold = contact_threshold_list[i]
        n_interfaces = len(interactions.get('interfaces', []))
        print(f"  Threshold {threshold}: {n_interfaces} interfaces")

    print("\n[DEBUG] alphabridge_dict keys:")
    print(f"  {list(alphabridge_dict.keys())}")

    print("\n[DEBUG] network_info keys:")
    print(f"  {list(network_info.keys())}")

    with open(f"{outdir}/alphabridge_data.json", "w") as file:
        file.write(json.dumps(alphabridge_dict, indent=4))

    with open(f"{outdir}/network_data.json", "w") as file:
        file.write(json.dumps(network_info, indent=4))


def main():
    args = parse_args()

    in_dir = args.in_dir
    mode = args.mode
    sample = args.sample
    plotting = args.plot
    score_mode = args.score_mode
    distance_cutoff = args.distance_cutoff
    use_domain_clustering = args.use_domain_clustering

    temp = in_dir.replace("af3_outputs","alphabridge_outputs")
    outdir = os.path.join(temp, 'AlphaBridge')
    print(outdir)
    if not os.path.isdir(outdir):
        os.makedirs(outdir)

    define_interfaces(in_dir, outdir, mode, sample, plotting, score_mode, distance_cutoff, use_domain_clustering)

    print('finished')


if __name__ == '__main__':
    main()
"""
python define_interfaces.py -i af3_outputs/seed1/gsrs_osemitamab \
    --score_mode distance_only \
    --distance_cutoff 8.0 \
    --plotting

"""