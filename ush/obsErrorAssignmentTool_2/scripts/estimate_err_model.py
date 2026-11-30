#!/usr/bin/env python3
import argparse
import os
import glob
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
from scipy.optimize import minimize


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
                    info[ch] = {'proxy': parts[1], 'y1': float(parts[2]), 'org': float(parts[3])}
    return info


def write_custom_txt(results, filepath, sensor):
    with open(filepath, 'w') as f:
        f.write(f"{sensor}::\n")
        f.write("! ch  cclr      ccld      tnoise   tnoise_cld   ptype      org\n")
        for r in results:
            ch, proxy, x1, y1, x2, y2, org = r
            f.write(f" {ch:2d}   {x1:7.3f}   {x2:7.3f}   {y1:6.3f}   {y2:8.3f}     {proxy:<8}   {org:6.3f}\n")
        f.write("::\n")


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


def binning_data(x_raw, y_raw, bins=50):
    valid = ~(np.isnan(x_raw) | np.isnan(y_raw))
    x_val, y_val = x_raw[valid], y_raw[valid]

    max_x = np.percentile(x_val, 99.9)
    if max_x == 0:
        max_x = 1.0

    x_bins = np.linspace(np.min(x_val), max_x, bins + 1)
    bin_centers = 0.5 * (x_bins[:-1] + x_bins[1:])
    indices = np.digitize(x_val, x_bins)

    counts = np.zeros(bins)
    stds = np.full(bins, np.nan)
    for i in range(1, bins + 1):
        mask = (indices == i)
        counts[i-1] = np.sum(mask)
        if counts[i-1] > 1:
            stds[i-1] = np.std(y_val[mask], ddof=1)
    return bin_centers, counts, stds


def fit_model(x, counts, y_raw, y1_init, penalty_val=1000.0):
    valid = (counts >= 10) & ~np.isnan(y_raw)
    x_fit, counts_fit, y_fit = x[valid], counts[valid], y_raw[valid]
    if len(x_fit) < 5:
        return None
    y_min_bin = y_fit[0]
    y1 = max(y1_init, y_min_bin) if y1_init > 0 else y_min_bin

    y_smooth = np.copy(y_fit)
    for i in range(1, len(y_fit) - 1):
        y_smooth[i] = np.mean(y_fit[i-1:i+2])

    w_all = np.sqrt(counts_fit)
    start_k = max(5, len(x_fit) - 5)
    for k in range(5, len(x_fit)):
        if y_smooth[k] > y1 * 1.1 and y_smooth[k] < y_smooth[k-1]:
            start_k = k - 1
            break
    end_k = len(x_fit) - 1
    for k in range(start_k, len(x_fit) - 2):
        if sum(1 for w in range(3) if abs(y_fit[k+w] - y_fit[k+w-1]) > y1) >= 3:
            end_k = max(start_k, k - 1)
            break

    eval_x, eval_y, eval_w = x_fit[:end_k + 1], y_fit[:end_k + 1], w_all[:end_k + 1]
    min_error, best_k, best_a, best_idx1 = float('inf'), len(eval_x)-1, 0.001, 0

    for k in range(start_k, end_k + 1):
        idx1 = next((i for i in range(k - 1, -1, -1) if y_smooth[i] <= y1), 0)
        if eval_x[k] <= eval_x[idx1]:
            continue
        X_diff = eval_x - eval_x[idx1]
        seg_w, seg_X, seg_Y = eval_w[idx1:k+1], X_diff[idx1:k+1], eval_y[idx1:k+1] - y1
        denom = np.sum(seg_w * (seg_X**2))
        a0 = max(0.001, np.sum(seg_w * seg_X * seg_Y) / denom if denom > 0 else 0.001)

        def get_y_pred(a_val):
            pred = np.zeros_like(eval_x)
            pred[:idx1+1] = y1
            if k > idx1:
                pred[idx1+1:k] = a_val * X_diff[idx1+1:k] + y1
            pred[k:] = a_val * (eval_x[k] - eval_x[idx1]) + y1
            return pred

        res_0 = eval_y - get_y_pred(a0)
        n_ignore = max(1, int(np.round(len(eval_x) * 0.05)))
        ignore_indices = np.argsort(res_0)[-n_ignore:]
        ignored_mask = np.zeros(len(eval_x), dtype=bool)
        ignored_mask[ignore_indices] = True

        def objective(params):
            if params[0] <= 0:
                return 1e12
            diff = eval_y - get_y_pred(params[0])
            penalty = np.ones_like(diff)
            mask_penalty = (diff > 0) & (~ignored_mask)
            penalty[mask_penalty] = penalty_val
            return np.sum(eval_w * penalty * (diff**2))

        res = minimize(objective, [a0], method='Nelder-Mead')
        if objective([res.x[0]]) < min_error:
            min_error, best_k, best_a, best_idx1 = objective([res.x[0]]), k, res.x[0], idx1

    x1, x2 = eval_x[best_idx1], eval_x[best_k]
    y2 = best_a * (x2 - x1) + y1
    return x1, y1, x2, y2


def plot_error_model(bin_centers, counts, stds, x1, y1, x2, y2, ch, proxy_type, surf, outdir, use_adjusted):
    fig, ax1 = plt.subplots(figsize=(10, 6))
    ax2 = ax1.twinx()

    valid_width = bin_centers[1] - bin_centers[0] if len(bin_centers) > 1 else 0.1
    ax2.bar(bin_centers, counts, width=valid_width*0.9, color='lightgray', alpha=0.5, label='Counts')
    ax2.set_ylabel('Number of Data (Counts)', color='gray')
    ax2.set_yscale('log')
    ax2.set_ylim(bottom=1)

    ax1.plot(bin_centers, stds, color='black', marker='.', linestyle=':', markersize=8, label='Std(O-B)')

    if x1 is not None and y1 is not None and x2 is not None and y2 is not None:
        x_model = np.linspace(min(bin_centers), max(bin_centers), 200)
        y_model = np.zeros_like(x_model)
        if x1 == x2:
            y_model.fill(y1)
        else:
            y_model = np.where(x_model <= x1, y1, y_model)
            y_model = np.where(x_model >= x2, y2, y_model)
            mask = (x_model > x1) & (x_model < x2)
            y_model[mask] = y1 + (y2 - y1) * (x_model[mask] - x1) / (x2 - x1)

        ax1.plot(x_model, y_model, color='red', linewidth=2.5, label='Estimated Model')

    valid_indices = np.where(counts >= 10)[0]
    if len(valid_indices) > 0:
        max_valid_x = bin_centers[valid_indices[-1]]
        ax1.set_xlim(left=np.min(bin_centers), right=max_valid_x * 1.05)

    ax1.set_xlabel(f'Proxy: {proxy_type}')

    y_label = 'Std(O-B) [K]' + (' (Bias Corrected)' if use_adjusted else ' (Unadjusted)')
    ax1.set_ylabel(y_label)

    title_suffix = " (Raw Data Only - Fitting Failed)" if x1 is None else ""
    ax1.set_title(f'Observation Error Model - Ch {ch} ({surf}){title_suffix}')
    ax1.grid(True, linestyle='--', alpha=0.5)

    lines1, labels1 = ax1.get_legend_handles_labels()
    ax1.legend(lines1, labels1, loc='upper left')

    ax1.set_zorder(ax2.get_zorder() + 1)
    ax1.patch.set_visible(False)

    plt.savefig(os.path.join(outdir, f"error_model_ch{ch:02d}_{surf}.png"), dpi=200, bbox_inches='tight')
    plt.close()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--diag_dir", required=True)
    parser.add_argument("-s", "--sensor", required=True)
    parser.add_argument("-e", "--errinfo", required=True)
    parser.add_argument("--out_csv", default="./output/csv")
    parser.add_argument("--out_png", default="./output/plots")
    parser.add_argument("--surf", choices=["all", "ocean", "land", "ice", "snow"], default="all")
    parser.add_argument("-c", "--channels", nargs="+", type=int)
    parser.add_argument("-b", "--bc", action="store_true", help="Use bias-corrected (adjusted) O-B")
    args = parser.parse_args()

    err_config = parse_errinfo(args.errinfo, args.sensor)
    if not err_config:
        print(f"Error: No configuration found for sensor '{args.sensor}' in {args.errinfo}")
        return

    results = []
    os.makedirs(args.out_csv, exist_ok=True)
    os.makedirs(args.out_png, exist_ok=True)

    for ch, config in err_config.items():
        if args.channels and ch not in args.channels:
            continue

        print(f"Processing Ch {ch} (Proxy: {config['proxy']}, Surface: {args.surf}, BC: {args.bc})")
        if config['proxy'] == 'const':
            results.append([ch, 'const', 0.0, config['org'], 1.0, config['org'], config['org']])
            continue

        proxy_val, omb_val = process_files(args.diag_dir, args.sensor, config['proxy'], ch, args.surf, args.bc)
        if proxy_val is not None and len(proxy_val) > 0:
            bin_centers, counts, stds = binning_data(proxy_val, omb_val, bins=100)
            fit_res = fit_model(bin_centers, counts, stds, config['y1'], penalty_val=1000.0)
            if fit_res:
                x1, y1, x2, y2 = fit_res
                results.append([ch, config['proxy'], x1, y1, x2, y2, config['org']])
                plot_error_model(bin_centers, counts, stds, x1, y1, x2, y2, ch, config['proxy'], args.surf, args.out_png, args.bc)
            else:
                print(f"Ch {ch}: Not enough valid bins for fitting. Plotting raw data only.")
                plot_error_model(bin_centers, counts, stds, None, None, None, None, ch, config['proxy'], args.surf, args.out_png, args.bc)
        else:
            print(f"Ch {ch}: No valid data points found.")

    out_txt = os.path.join(args.out_csv, f"estimated_parameters_{args.surf}.txt")
    write_custom_txt(results, out_txt, args.sensor)
    print(f"Parameter estimation complete. Saved to {out_txt}")


if __name__ == "__main__":
    main()
