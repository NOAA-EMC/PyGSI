#!/usr/bin/env python3
import argparse
import os
import glob
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.stats import binned_statistic

def parse_errinfo(errinfo_path, sensor):
    info = {}
    in_block = False
    with open(errinfo_path, 'r') as f:
        for line in f:
            line = line.strip()
            if line == f"{sensor}::":
                in_block = True
                continue
            if in_block and line == "::":
                break
            if in_block and not line.startswith('elem') and not line.startswith('!'):
                parts = line.split()
                if len(parts) >= 4:
                    ch = int(parts[0])
                    info[ch] = {'proxy': parts[1]}
    return info

def calculate_proxy(file_ds, proxy_type, ch_target, surf_type='all', use_adjusted=False):
    ch_idx = file_ds["Channel_Index"].values
    mask_target = (ch_idx == ch_target)
    
    omb_var = "Obs_Minus_Forecast_adjusted" if use_adjusted else "Obs_Minus_Forecast_unadjusted"
    omb_target = file_ds[omb_var][mask_target].values
    
    if surf_type == 'ocean': surf_mask = file_ds["Water_Fraction"][mask_target].values >= 0.99
    elif surf_type == 'land': surf_mask = file_ds["Land_Fraction"][mask_target].values >= 0.99
    elif surf_type == 'ice': surf_mask = file_ds["Ice_Fraction"][mask_target].values >= 0.99
    elif surf_type == 'snow': surf_mask = file_ds["Snow_Fraction"][mask_target].values >= 0.99
    else: surf_mask = np.ones(len(omb_target), dtype=bool)

    proxy_values = None
    if proxy_type.startswith('clw'):
        proxy_values = (file_ds["clw_guess"][mask_target].values + file_ds["clw_obs"][mask_target].values) / 2.0
    elif proxy_type.startswith('CE'):
        ref_ch = int(proxy_type[2:])
        mask_ref = (ch_idx == ref_ch)
        obs_ref = file_ds["Observation"][mask_ref].values
        fg_all_ref = file_ds["Simulated_Tb_all-sky"][mask_ref].values 
        fg_clr_ref = file_ds["Simulated_Tb_clr-sky"][mask_ref].values 
        proxy_values = 0.5 * (np.abs(obs_ref - fg_clr_ref) + np.abs(fg_all_ref - fg_clr_ref))
    elif proxy_type.startswith('SI'):
        chA, chB = int(proxy_type[2:4]), int(proxy_type[4:6])
        maskA, maskB = (ch_idx == chA), (ch_idx == chB)
        obsA, obsB = file_ds["Observation"][maskA].values, file_ds["Observation"][maskB].values
        fg_allA, fg_allB = file_ds["Simulated_Tb_all-sky"][maskA].values, file_ds["Simulated_Tb_all-sky"][maskB].values
        fg_clrA, fg_clrB = file_ds["Simulated_Tb_clr-sky"][maskA].values, file_ds["Simulated_Tb_clr-sky"][maskB].values
        proxy_values = 0.5 * (np.abs(obsA - obsB - fg_clrA + fg_clrB) + np.abs(fg_allA - fg_allB - fg_clrA + fg_clrB))
    elif proxy_type == 'const':
        proxy_values = np.zeros_like(omb_target)
        
    if proxy_values is not None:
        valid_mask = surf_mask & (proxy_values < 1000.0) & (np.abs(omb_target) <= 200.0) & ~np.isnan(proxy_values) & ~np.isnan(omb_target)
        proxy_values = proxy_values[valid_mask]
        omb_target = omb_target[valid_mask]
        
    return proxy_values, omb_target

def process_files(diag_dir, sensor, proxy_type, ch_target, surf_type, use_adjusted):
    nc_files = glob.glob(os.path.join(diag_dir, f"diag_{sensor}_ges*.nc4"))
    if not nc_files: return None, None
    all_proxy, all_omb = [], []
    for fpath in nc_files:
        with xr.open_dataset(fpath) as ds:
            p, o = calculate_proxy(ds, proxy_type, ch_target, surf_type, use_adjusted)
            if p is not None and len(p) > 0:
                all_proxy.append(p)
                all_omb.append(o)
    if not all_proxy: return None, None
    return np.concatenate(all_proxy), np.concatenate(all_omb)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--diag_dir", required=True)
    parser.add_argument("-s", "--sensor", required=True)
    parser.add_argument("-e", "--errinfo", required=True, help="errinfo.txt path")
    parser.add_argument("--out_png", default="./output/hist2d")
    parser.add_argument("--surf", choices=["all", "ocean", "land", "ice", "snow"], default="all")
    parser.add_argument("--channels", nargs="+", type=int)
    parser.add_argument("-b", "--bc", action="store_true", help="Use bias-corrected (adjusted) O-B")
    args = parser.parse_args()

    os.makedirs(args.out_png, exist_ok=True)
    
    err_config = parse_errinfo(args.errinfo, args.sensor)
    if not err_config:
        print(f"Error: No configuration found for sensor '{args.sensor}' in {args.errinfo}")
        return

    for ch, config in err_config.items():
        if args.channels and ch not in args.channels:
            continue
            
        proxy_type = config['Proxy'] if 'Proxy' in config else config['proxy']
        
        if proxy_type == 'const':
            print(f"Skipping 2D Histogram for Channel {ch} (const proxy).")
            continue

        print(f"Plotting 2D Histogram for Channel {ch} (Proxy: {proxy_type}, Surface: {args.surf}, BC: {args.bc})...")
        proxy_val, omb_val = process_files(args.diag_dir, args.sensor, proxy_type, ch, args.surf, args.bc)
        
        if proxy_val is None or omb_val is None or len(omb_val) == 0: 
            print(f"Ch {ch}: No valid data points found.")
            continue
            
        fig, ax = plt.subplots(figsize=(10, 6))

        max_abs_y = np.percentile(np.abs(omb_val), 99.9)
        if max_abs_y == 0: max_abs_y = 1.0 
        
        max_x = np.percentile(proxy_val, 99.9) 
        x_bins = np.linspace(np.min(proxy_val), max_x, 100)
        y_bins = np.linspace(-max_abs_y, max_abs_y, 100)
 
        counts, xedges, yedges, im = ax.hist2d(proxy_val, omb_val, bins=[x_bins, y_bins], 
                                               norm=LogNorm(), cmap='viridis')
         
        cbar = fig.colorbar(im, ax=ax)
        cbar.set_label('Frequency (Log Scale)')
 
        bin_means, bin_edges, binnumber = binned_statistic(proxy_val, omb_val, statistic='mean', bins=x_bins)
        bin_centers = 0.5 * (bin_edges[1:] + bin_edges[:-1])
        
        ax.plot(bin_centers, bin_means, color='red', linewidth=2.5, marker='.', markersize=6, label='Mean O-B')

        ax.axhline(0, color='white', linestyle='--', linewidth=1.5, alpha=0.7)
        ax.axhline(0, color='black', linestyle=':', linewidth=1.5, alpha=0.7)
 
        bc_label = "(Bias Corrected)" if args.bc else "(Unadjusted)"
        ax.set_title(f'2D Histogram of O-B vs Proxy - Ch {ch} ({args.surf}) {bc_label}')
        ax.set_xlabel(f'Cloud Proxy ({proxy_type})')
        ax.set_ylabel('Raw O-B [K]')
        ax.set_xlim(np.min(proxy_val), max_x)
        ax.set_ylim(-max_abs_y, max_abs_y)
        ax.legend(loc='upper right')
        ax.grid(True, linestyle=':', alpha=0.5)
        
        out_file = os.path.join(args.out_png, f"pic_hist2d_raw_ob_ch{ch:02d}_{args.surf}.png")
        plt.savefig(out_file, dpi=200, bbox_inches='tight')
        plt.close()

    print(f"2D Histograms generated successfully in: {args.out_png}")

if __name__ == "__main__":
    main()
