#!/usr/bin/env python3
"""
OHM Model: Merge Array Outputs
=====================================================
Merges both the ZPC (Partonic) and ART (Hadronic) diagnostic files.
Properly handles the adaptive timesteps and events stacked vertically.
"""
import numpy as np
import glob
import sys
import os

output_dir = 'output'

def merge_dataset(file_prefix, output_filename, t_grid):
    files = sorted(glob.glob(os.path.join(output_dir, f'{file_prefix}_*.dat')))
    files = [f for f in files if '_merged' not in f]
    
    if not files:
        print(f"No data files found for prefix {file_prefix}")
        return False
        
    print(f"\nProcessing {file_prefix} ({len(files)} files)...")
    
    all_events = []
    for f in files:
        try:
            raw = np.loadtxt(f)
            if raw.ndim == 1:
                raw = raw.reshape(1, -1)
            if len(raw) < 2:
                continue
            # Split by detecting when time drops (new event)
            t_col = raw[:, 1]
            split_indices = np.where(np.diff(t_col) < 0)[0] + 1
            event_chunks = np.split(raw, split_indices)
            
            for evt_data in event_chunks:
                t = evt_data[:, 1]
                
                if len(t) < 3:
                    continue
                good = t <= 100.0
                if np.sum(good) < 3:
                    continue
                    
                all_events.append(evt_data[good])
        except Exception as e:
            print(f"  Skipping {f}: {e}")
            
    print(f"Total valid events: {len(all_events)}")
    if not all_events:
        return False
        
    ncols = all_events[0].shape[1]
    sum_vals = np.zeros((len(t_grid), ncols - 1))
    count = np.zeros(len(t_grid))
    
    n_good = 0
    for evt in all_events:
        t_evt = evt[:, 1]
        t_min_evt = t_evt[0]
        t_max_evt = t_evt[-1]
        
        interp_row = np.zeros((len(t_grid), ncols - 1))
        interp_row[:, 0] = t_grid
        
        for col_out in range(1, ncols - 1):
            col_in = col_out + 1
            interp_row[:, col_out] = np.interp(
                t_grid, t_evt, evt[:, col_in],
                left=np.nan, right=np.nan
            )
            
        valid = (t_grid >= t_min_evt) & (t_grid <= t_max_evt)
        valid &= ~np.isnan(interp_row[:, 1])
        
        sum_vals[valid] += interp_row[valid]
        count[valid] += 1
        n_good += 1
        
    merged = np.zeros((len(t_grid), ncols - 1))
    for i in range(len(t_grid)):
        if count[i] > 0:
            merged[i] = sum_vals[i] / count[i]
        else:
            merged[i] = np.nan
            
    merged[:, 0] = t_grid
    valid_rows = count > 0
    merged = merged[valid_rows]
    
    outpath = os.path.join(output_dir, output_filename)
    np.savetxt(outpath, merged, fmt='%15.6e')
    print(f"Saved merged output to {outpath} ({len(merged)} time points)")
    return True

if __name__ == '__main__':
    # ── Common Time Grids ────────────────────────────────────────────────
    # ZPC Grid (0 to 15 fm/c)
    t_zpc = np.concatenate([
        np.arange(0.0, 5.01, 0.1),
        np.arange(5.5, 15.01, 0.5)
    ])
    
    # ART Grid (0 to 100 fm/c, coarse at late times)
    t_art = np.concatenate([
        np.arange(0.0, 20.01, 0.5),
        np.arange(21.0, 50.01, 1.0),
        np.arange(55.0, 101.0, 5.0)
    ])
    
    merge_dataset('ohm_time_evolution', 'ohm_time_evolution_merged.dat', t_zpc)
    merge_dataset('ohm_art_time_evolution', 'ohm_art_time_evolution_merged.dat', t_art)

