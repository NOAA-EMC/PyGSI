#!/usr/bin/env python3
import argparse
import os
import glob
import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde, norm


def parse_custom_txt(filepath, sensor):
    records = []
    in_block = False
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if line == f"{sensor}::":
                in_block = True
                continue
            if in_block and line == "::":
                break
            if in_block and not line.startswith('!') and line:
                parts = line.split()
                if len(parts) >= 7:
                    records.append({
                        'Channel': int(parts[0]),
                        'x1': float(parts[1]),
                        'x2': float(parts[2]),
                        'y1': float(parts[3]),
                        'y2': float(parts[4]),
                        'Proxy': parts[5],
                        'org': float(parts[6])
                    })
    return records


def calculate_proxy(file_ds, proxy_type, ch_target, surf_type='all', use_adjusted=False):
    ch_idx = file_ds["Channel_Index"].values
    mask_target = (ch_idx == ch_target)

    omb_var = "Obs_Minus_Forecast_adjusted" if use_adjusted else "Obs_Minus_Forecast_unadjusted"
    omb_target = file_ds[omb_var][mask_target].values

    if surf_type == 'ocean':
        surf_mask = file_ds["Water_Fraction"][mask_target].values >= 0.99
    elif surf_type == 'land':
        surf_mask = file_ds["Land_Fraction"][mask_target].values >= 0.99
    elif surf_type == 'ice':
        surf_mask = file_ds["Ice_Fraction"][mask_target].values >= 0.99
    elif surf_type == 'snow':
        surf_mask = file_ds["Snow_Fraction"][mask_target].values >= 0.99
    else:
        surf_mask = np.ones(len(omb_target), dtype=bool)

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
    if not nc_files:
        return None, None
    all_proxy, all_omb = [], []
    for fpath in nc_files:
        with xr.open_dataset(fpath) as ds:
            p, o = calculate_proxy(ds, proxy_type, ch_target, surf_type, use_adjusted)
            if p is not None and len(p) > 0:
                all_proxy.append(p)
                all_omb.append(o)
    if not all_proxy:
        return None, None
    return np.concatenate(all_proxy), np.concatenate(all_omb)


def get_dynamic_errors(proxy_val, x1, y1, x2, y2):
    err = np.zeros_like(proxy_val)
    if x1 == x2:
        return np.full_like(proxy_val, y1)
    err = np.where(proxy_val <= x1, y1, err)
    err = np.where(proxy_val >= x2, y2, err)
    mask_mid = (proxy_val > x1) & (proxy_val < x2)
    err[mask_mid] = y1 + (y2 - y1) * (proxy_val[mask_mid] - x1) / (x2 - x1)
    return err


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--diag_dir", required=True)
    parser.add_argument("-s", "--sensor", required=True)
    parser.add_argument("-t", "--txt_file", required=True)
    parser.add_argument("--out_png", default="./output/histograms")
    parser.add_argument("--surf", choices=["all", "ocean", "land", "ice", "snow"], default="all")
    parser.add_argument("--channels", nargs="+", type=int)
    parser.add_argument("-b", "--bc", action="store_true", help="Use bias-corrected (adjusted) O-B")
    args = parser.parse_args()

    os.makedirs(args.out_png, exist_ok=True)
    records = parse_custom_txt(args.txt_file, args.sensor)

    for row in records:
        ch = row['Channel']
        if args.channels and ch not in args.channels:
            continue

        proxy_type = row['Proxy']
        x1, y1, x2, y2, org = row['x1'], row['y1'], row['x2'], row['y2'], row['org']

        print(f"Plotting Histogram for Channel {ch} (Proxy: {proxy_type}, Surface: {args.surf}, BC: {args.bc})...")
        proxy_val, omb_val = process_files(args.diag_dir, args.sensor, proxy_type, ch, args.surf, args.bc)

        if proxy_val is None or omb_val is None or len(omb_val) == 0:
            continue

        valid = ~np.isnan(omb_val) & ~np.isnan(proxy_val)
        proxy_val, omb_val = proxy_val[valid], omb_val[valid]

        norm_old = omb_val / org
        err_new = np.full_like(proxy_val, y1) if proxy_type == 'const' else get_dynamic_errors(proxy_val, x1, y1, x2, y2)
        norm_new = omb_val / err_new

        fig, ax = plt.subplots(figsize=(10, 6))
        x_grid = np.linspace(-10, 10, 500)

        mean_old, std_old = np.mean(norm_old), np.std(norm_old)
        mean_new, std_new = np.mean(norm_new), np.std(norm_new)

        ax.axvline(x=0, color='black', linestyle='-', linewidth=1, alpha=0.5)

        kde_old = gaussian_kde(norm_old)
        ax.plot(x_grid, kde_old.evaluate(x_grid), color='blue', linewidth=2.5,
                label=f'Original (μ={mean_old:.2f}, σ={std_old:.2f})')

        kde_new = gaussian_kde(norm_new)
        ax.plot(x_grid, kde_new.evaluate(x_grid), color='red', linewidth=2.5,
                label=f'New (μ={mean_new:.2f}, σ={std_new:.2f})')

        ax.plot(x_grid, norm.pdf(x_grid, mean_old, std_old), color='blue', linestyle='--', linewidth=1.5, alpha=0.8)
        ax.plot(x_grid, norm.pdf(x_grid, mean_new, std_new), color='red', linestyle='--', linewidth=1.5, alpha=0.8)

        bc_label = "(Bias Corrected)" if args.bc else "(Unadjusted)"
        ax.set_title(f'Normalized O-B Histogram - Ch {ch} (Proxy: {proxy_type}, Surf: {args.surf}) {bc_label}')
        ax.set_xlabel('Normalized O-B (O-B / Error)')
        ax.set_ylabel('Probability Density')
        ax.set_yscale('log')
        ax.set_xlim(-10, 10)
        ax.set_ylim(bottom=1e-4, top=1e1)
        ax.grid(True, linestyle=':', alpha=0.5)
        ax.legend(loc='upper right', fontsize=12)

        plt.savefig(os.path.join(args.out_png, f"hist_norm_ob_ch{ch:02d}_{args.surf}.png"), dpi=200, bbox_inches='tight')
        plt.close()

    print(f"Histograms generated successfully in: {args.out_png}")


if __name__ == "__main__":
    main()
