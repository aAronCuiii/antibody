"""
Complete WALLE Pipeline: AlphaFold3 → Epitope/Paratope Predictions

Usage:
    # Single structure
    python run_walle_pipeline.py single \
        --mmcif af3_outputs/seed1/gsrs_omectatug/fold_gsrs_omectatug_model_0.cif \
        --checkpoint checkpoint/major-sweep-15/rank_1-epoch_104.pt \
        --output predictions/antibody
    
    # Batch processing
    python run_walle_pipeline.py batch \
        --input_dir af3_outputs/seed1 \
        --checkpoint checkpoint/major-sweep-15/rank_0-epoch_85.pt \
        --output_dir walle_predictions
"""
import os
os.environ['PYTORCH_JIT'] = '0'  # Fix torch_geometric JIT compilation error

import argparse
from pathlib import Path
import pandas as pd


def predict_single_structure(
    mmcif_path: str,
    checkpoint_path: str,
    output_path: str,
    antibody_chains: list = ['A', 'B'],
    antigen_chains: list = ['C'],
    config_path: str = None,
    antibody_id: str = None,
    cdr_csv_path: str = 'bcr_cdr_vj_summary_filtered.csv',
    esm_model_name_or_path: str = '/root/.cache/huggingface/esm2_t33_650M',
    threshold: float = None,
    working_dir: str = None,
):
    """
    Process single AF3 structure through complete pipeline
    
    Args:
        mmcif_path: Path to AlphaFold3 mmCIF file
        checkpoint_path: Path to WALLE checkpoint (.pt file)
        output_path: Output path (without extension)
        antibody_chains: List of antibody chain IDs
        antigen_chains: List of antigen chain IDs
    
    Returns:
        Dictionary with prediction results
    """
    print(f"\n{'='*80}")
    print(f"WALLE PREDICTION PIPELINE")
    print(f"{'='*80}")
    print(f"Input: {mmcif_path}")
    print(f"Output: {output_path}")
    
    # Step 1: Convert AF3 structure to graph
    print(f"\n{'='*80}")
    print(f"STEP 1: Convert Structure to Graph")
    print(f"{'='*80}")
    
    from walle_pipeline.af3_to_walle import AF3ToWALLE

    converter = AF3ToWALLE(
        cdr_csv_path=cdr_csv_path,
        esm_model_name_or_path=esm_model_name_or_path,
    )
    pair_data = converter.convert(
        mmcif_path=Path(mmcif_path),
        antibody_chains=antibody_chains,
        antigen_chains=antigen_chains,
        working_dir=Path(working_dir) if working_dir else None,
        antibody_id=antibody_id,
    )
    
    # Step 2: Load model and predict
    print(f"\n{'='*80}")
    print(f"STEP 2: Predict Epitope/Paratope")
    print(f"{'='*80}")
    
    from walle_pipeline.walle_predictor import WALLEPredictor

    predictor = WALLEPredictor(checkpoint_path, config_path=config_path)
    results = predictor.predict(pair_data, threshold=threshold)
    
    # Step 3: Save results
    print(f"\n{'='*80}")
    print(f"STEP 3: Save Results")
    print(f"{'='*80}")
    
    predictor.save_predictions(results, output_path)
    
    print(f"\n{'='*80}")
    print(f"[COMPLETE] Pipeline finished successfully")
    print(f"{'='*80}")
    
    return results


def batch_predict(
    input_dir: str,
    checkpoint_path: str,
    output_dir: str = 'walle_predictions',
    antibody_chains: list = ['A', 'B'],
    antigen_chains: list = ['C'],
    config_path: str = None,
    cdr_csv_path: str = 'bcr_cdr_vj_summary_filtered.csv',
    esm_model_name_or_path: str = '/root/.cache/huggingface/esm2_t33_650M',
    threshold: float = None,
    working_dir: str = None,
):
    """
    Batch process all AF3 structures in a directory
    
    Args:
        input_dir: Parent directory containing AF3 output folders
        checkpoint_path: Path to WALLE checkpoint
        output_dir: Output directory for predictions
        antibody_chains: Antibody chain IDs
        antigen_chains: Antigen chain IDs
    
    Creates:
        - {output_dir}/{antibody_name}_paratope.csv for each structure
        - {output_dir}/{antibody_name}_epitope.csv for each structure
        - {output_dir}/walle_summary.csv with all results
    """
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(exist_ok=True, parents=True)
    
    # Find all mmCIF files
    mmcif_files = list(input_dir.glob('*/fold_*_model_0.cif'))
    if not mmcif_files:
        mmcif_files = list(input_dir.glob('*/*.cif'))
    
    print(f"\n{'='*80}")
    print(f"BATCH PROCESSING")
    print(f"{'='*80}")
    print(f"Found {len(mmcif_files)} structures in {input_dir}")
    
    summary = []
    successful = 0
    failed = 0
    
    for i, mmcif_path in enumerate(mmcif_files, 1):
        antibody_name = mmcif_path.parent.name
        
        print(f"\n{'#'*80}")
        print(f"[{i}/{len(mmcif_files)}] Processing: {antibody_name}")
        print(f"{'#'*80}")
        
        try:
            results = predict_single_structure(
                mmcif_path=str(mmcif_path),
                checkpoint_path=checkpoint_path,
                output_path=str(output_dir / antibody_name),
                antibody_chains=antibody_chains,
                antigen_chains=antigen_chains,
                config_path=config_path,
                cdr_csv_path=cdr_csv_path,
                esm_model_name_or_path=esm_model_name_or_path,
                threshold=threshold,
                working_dir=working_dir,
            )
            
            summary.append({
                'antibody': antibody_name,
                'n_paratope': results['n_paratope'],
                'n_epitope': results['n_epitope'],
                'mean_paratope_prob': results['paratope_prob'].mean(),
                'max_paratope_prob': results['paratope_prob'].max(),
                'mean_epitope_prob': results['epitope_prob'].mean(),
                'max_epitope_prob': results['epitope_prob'].max(),
                'status': 'success'
            })
            
            successful += 1
            print(f"✓ SUCCESS")
            
        except Exception as e:
            print(f"\n[ERROR] Failed to process {antibody_name}")
            print(f"Error: {e}")
            
            summary.append({
                'antibody': antibody_name,
                'n_paratope': 0,
                'n_epitope': 0,
                'mean_paratope_prob': 0,
                'max_paratope_prob': 0,
                'mean_epitope_prob': 0,
                'max_epitope_prob': 0,
                'status': f'failed: {str(e)[:100]}'
            })
            
            failed += 1
            print(f"✗ FAILED")
            
            # Print traceback for debugging
            import traceback
            traceback.print_exc()
            continue
    
    # Save summary
    summary_df = pd.DataFrame(summary)
    summary_path = output_dir / 'walle_summary.csv'
    summary_df.to_csv(summary_path, index=False)
    
    print(f"\n{'='*80}")
    print(f"BATCH PROCESSING COMPLETE")
    print(f"{'='*80}")
    print(f"Successful: {successful}/{len(mmcif_files)}")
    print(f"Failed: {failed}/{len(mmcif_files)}")
    print(f"\nSummary saved to: {summary_path}")
    print(f"Individual predictions in: {output_dir}/")
    print(f"{'='*80}")


def main():
    """Command-line interface"""
    parser = argparse.ArgumentParser(
        description='WALLE Epitope/Paratope Prediction Pipeline',
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    
    subparsers = parser.add_subparsers(dest='command', help='Command to run')
    
    # Single structure prediction
    single_parser = subparsers.add_parser('single', help='Predict single structure')
    single_parser.add_argument('--mmcif', required=True, help='Path to mmCIF file')
    single_parser.add_argument('--checkpoint', required=True, help='Path to checkpoint')
    single_parser.add_argument('--config', help='Path to checkpoint config.yaml')
    single_parser.add_argument('--output', required=True, help='Output path (no extension)')
    single_parser.add_argument('--antibody-id', help='Override antibody ID used for CDR lookup')
    single_parser.add_argument('--cdr-csv', default='bcr_cdr_vj_summary_filtered.csv',
                              help='Path to antibody CDR CSV')
    single_parser.add_argument('--esm-model', default='/root/.cache/huggingface/esm2_t33_650M',
                              help='Local path or model name for ESM2 antigen embeddings')
    single_parser.add_argument('--threshold', type=float,
                              help='Residue score cutoff; defaults to hparams.num_edge_cutoff from config')
    single_parser.add_argument('--working-dir',
                              help='Directory for temporary converted PDB files')
    single_parser.add_argument('--ab-chains', nargs='+', default=['A', 'B'], 
                              help='Antibody chain IDs (default: A B)')
    single_parser.add_argument('--ag-chains', nargs='+', default=['C'],
                              help='Antigen chain IDs (default: C)')
    
    # Batch prediction
    batch_parser = subparsers.add_parser('batch', help='Batch predict multiple structures')
    batch_parser.add_argument('--input_dir', required=True, help='Input directory')
    batch_parser.add_argument('--checkpoint', required=True, help='Path to checkpoint')
    batch_parser.add_argument('--config', help='Path to checkpoint config.yaml')
    batch_parser.add_argument('--output_dir', default='walle_predictions', help='Output directory')
    batch_parser.add_argument('--cdr-csv', default='bcr_cdr_vj_summary_filtered.csv',
                             help='Path to antibody CDR CSV')
    batch_parser.add_argument('--esm-model', default='/root/.cache/huggingface/esm2_t33_650M',
                             help='Local path or model name for ESM2 antigen embeddings')
    batch_parser.add_argument('--threshold', type=float,
                             help='Residue score cutoff; defaults to hparams.num_edge_cutoff from config')
    batch_parser.add_argument('--working-dir',
                             help='Directory for temporary converted PDB files')
    batch_parser.add_argument('--ab-chains', nargs='+', default=['A', 'B'],
                             help='Antibody chain IDs (default: A B)')
    batch_parser.add_argument('--ag-chains', nargs='+', default=['C'],
                             help='Antigen chain IDs (default: C)')
    
    args = parser.parse_args()
    
    if args.command == 'single':
        predict_single_structure(
            mmcif_path=args.mmcif,
            checkpoint_path=args.checkpoint,
            output_path=args.output,
            config_path=args.config,
            antibody_id=args.antibody_id,
            cdr_csv_path=args.cdr_csv,
            esm_model_name_or_path=args.esm_model,
            threshold=args.threshold,
            working_dir=args.working_dir,
            antibody_chains=args.ab_chains,
            antigen_chains=args.ag_chains
        )
    elif args.command == 'batch':
        batch_predict(
            input_dir=args.input_dir,
            checkpoint_path=args.checkpoint,
            output_dir=args.output_dir,
            config_path=args.config,
            cdr_csv_path=args.cdr_csv,
            esm_model_name_or_path=args.esm_model,
            threshold=args.threshold,
            working_dir=args.working_dir,
            antibody_chains=args.ab_chains,
            antigen_chains=args.ag_chains
        )
    else:
        parser.print_help()


if __name__ == '__main__':
    main()
