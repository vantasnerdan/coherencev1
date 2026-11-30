#!/usr/bin/env python3
"""Render the three mapped figures from capsule CSV/JSON, without native engines.

Supply an external output directory; no images belong in the source capsule.
Usage: python source/render_figures.py --data figures --out RENDER_DIRECTORY
Requires NumPy and Matplotlib.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def values(table, key):
    return np.array([float(row[key]) for row in table])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    summary = json.loads((args.data/'summary.json').read_text())
    labels = {'quantum_bead':'P8 nuclear beads (5–10 ps)', 'quantum_centroid':'P8 centroids (5–10 ps)', 'classical':'Classical NVE (0–4.05 ps)'}
    colors = {'quantum_bead':'#2166ac','quantum_centroid':'#67a9cf','classical':'#b2182b'}
    radial = rows(args.data/'registered_site_radial_density.csv')
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.7))
    for population in labels:
        table = [r for r in radial if r['population']==population]
        x = (values(table,'r_lo_A')+values(table,'r_hi_A'))/2
        y = values(table,'radial_density_per_A')
        for ax in axes:
            ax.step(x,y,where='mid',label=labels[population],color=colors[population])
            ax.set_xlabel('Registered-site radius (Å)')
            ax.set_ylabel('Radial probability density (Å⁻¹)')
    axes[0].set_xlim(0,1.2)
    axes[1].set_xlim(0,4)
    axes[1].set_yscale('log')
    axes[0].legend(fontsize=8)
    fig.suptitle('Actual coordinate histograms; common 0.02 Å bins and unit integral')
    fig.tight_layout()
    fig.savefig(args.out/'figure-1-site-density.svg')
    plt.close(fig)
    quantum = rows(args.data/'quantum_time.csv')
    thermo = rows(args.data/'quantum_thermodynamics.csv')
    fig,axes = plt.subplots(3,1,figsize=(7,7),sharex=True)
    axes[0].plot(values(quantum,'time_ps'),values(quantum,'bead_rg_rms_A'),color=colors['quantum_bead'])
    axes[0].set_ylabel('Ring radius RMS (Å)')
    axes[1].plot(values(quantum,'time_ps'),values(quantum,'bead_site_rms_A'),label='Nuclear beads',color=colors['quantum_bead'])
    axes[1].plot(values(quantum,'time_ps'),values(quantum,'centroid_site_rms_A'),label='Centroids',color=colors['quantum_centroid'])
    axes[1].set_ylabel('Site RMS (Å)')
    axes[1].legend(fontsize=8)
    axes[2].plot(values(thermo,'time_ps'),values(thermo,'centroid_virial_pressure_GPa'),lw=.6,color='#444444')
    axes[2].axhline(summary['pressure_cv_GPa'],ls='--',color='black',label=f"Mean {summary['pressure_cv_GPa']:.3f} GPa")
    axes[2].set_ylabel('Quantum pressure (GPa)')
    axes[2].set_xlabel('PIMD integration clock (ps); not real-time quantum dynamics')
    axes[2].legend(fontsize=8)
    axes[2].set_xlim(5,10)
    fig.suptitle('Steady internal spreading coexists with changing site populations')
    fig.tight_layout()
    fig.savefig(args.out/'figure-2-spread-and-pressure.svg')
    plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(10,7))
    for column,filename,kind,key in [(0,'nearest_DD_probability.csv','Directed nearest neighbour','cumulative_probability_below_hi'),
                                      (1,'all_pair_DD_probability.csv','All unordered D–D pairs','cumulative_probability_le_hi')]:
        allrows=rows(args.data/filename)
        for population in ['quantum_bead','classical']:
            table=[r for r in allrows if r['population']==population]
            x=(values(table,'r_lo_A')+values(table,'r_hi_A'))/2
            y=values(table,'probability_per_bin')
            axes[0,column].step(x,y,where='mid',label=labels[population],color=colors[population])
            axes[1,column].step(values(table,'r_hi_A'),values(table,key),where='post',color=colors[population])
        for ax in axes[:,column]:
            ax.axvline(2,color='#777777',ls=':')
            ax.set_xlim(1.5,3)
            ax.set_xlabel('D–D distance (Å)')
        axes[0,column].set_title(kind)
        axes[0,column].set_yscale('log')
        axes[0,column].set_ylabel('Probability per 0.02 Å bin')
        axes[1,column].set_yscale('log')
        axes[1,column].set_ylabel('Cumulative spatial probability')
    axes[0,0].legend(fontsize=8)
    fig.suptitle('Correlated spatial exposures, not collisions or independent trials')
    fig.tight_layout()
    fig.savefig(args.out/'figure-3-DD-spatial-tails.svg')
    plt.close(fig)


if __name__=='__main__':
    main()
