import os
import glob
from define_interfaces import define_interfaces

def batch_process_folders(parent_dir, **kwargs):
    subdirs = [d for d in glob.glob(os.path.join(parent_dir, '*')) if os.path.isdir(d)]
    
    print(f"[INFO] Found {len(subdirs)} folders to process")
    print("="*80)
    
    results = {'success': [], 'failed': []}
    
    for i, in_dir in enumerate(subdirs, 1):
        folder_name = os.path.basename(in_dir)
        print(f"\n[{i}/{len(subdirs)}] Processing: {folder_name}")
        print("-"*80)
        
        try:
            outdir = os.path.join(in_dir, 'AlphaBridge')
            os.makedirs(outdir, exist_ok=True)
            
            define_interfaces(
                in_dir=in_dir,
                outdir=outdir,
                **kwargs
            )
            
            results['success'].append(folder_name)
            print(f"✓ {folder_name}")
            
        except Exception as e:
            results['failed'].append((folder_name, str(e)))
            print(f"✗ {folder_name}: {e}")
    
    print("\n" + "="*80)
    print(f"Success: {len(results['success'])}/{len(subdirs)}")
    if results['failed']:
        print("\nFailed:")
        for name, err in results['failed']:
            print(f"  {name}: {err}")
    
    return results

if __name__ == '__main__':
    batch_process_folders(
        parent_dir='af3_outputs/seed1',
        mode='AF3',
        sample='1',
        plotting=True,
        score_mode='distance_only',
        distance_cutoff=8.0,
        use_domain_clustering=False
    )