"""
costeslab.stats
===============
Statistical analysis for imaging data — ANOVA, Tukey post-hoc tests,
and publication-ready plots with significance annotations.

Refactored from ovary_average_by_factor_and_animal.py
(Sylvain V. Costes, NASA, September 2024).

Authors: Sylvain Costes (Costes Lab, NASA Ames / University of Pittsburgh)
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from pathlib import Path
from scipy.stats import f_oneway
from statsmodels.stats.multicomp import pairwise_tukeyhsd


# ── Data loading ───────────────────────────────────────────────────────────

def load_summary(summary_path, treatment_file=None,
                 animal_col='File Name', animal_sep='_', animal_idx=0):
    """
    Load a nuc_summary TSV and optionally merge with treatment metadata.

    Parameters
    ----------
    summary_path   : str or Path — nuc_summary_DATE.txt or summary.tsv
    treatment_file : str or Path or None — CSV with treatment metadata
    animal_col     : str — column containing animal/file identifier
    animal_sep     : str — separator to split animal ID from filename
    animal_idx     : int — index of animal ID after split

    Returns
    -------
    pd.DataFrame
    """
    df = pd.read_csv(str(summary_path), sep='\t')

    # Extract animal number from filename
    if animal_col in df.columns:
        df['Animal Number'] = df[animal_col].apply(
            lambda x: x.split(animal_sep)[animal_idx]
        )

    # Normalize spots by nuclear area if both columns present
    if 'nfoci' in df.columns and 'nuc_area_um2' in df.columns:
        df['Spots_per_Nuclear_Area'] = df['nfoci'] / df['nuc_area_um2']

    # Merge treatment metadata if provided
    if treatment_file is not None:
        treatment_data = pd.read_csv(str(treatment_file))
        df = df.merge(
            treatment_data,
            left_on='Animal Number',
            right_on='Source Name',
            how='left'
        )

    return df


# ── Statistics ─────────────────────────────────────────────────────────────

def compute_sample_stats(data, group_cols, metric_cols):
    """
    Compute mean and SEM at sample level (per image/field of view).

    Parameters
    ----------
    data        : pd.DataFrame
    group_cols  : list of str — columns to group by
    metric_cols : list of str — columns to compute stats on

    Returns
    -------
    pd.DataFrame — mean and SEM per group
    """
    return data.groupby(group_cols).agg(
        {col: ['mean', lambda x: x.std() / np.sqrt(len(x))]
         for col in metric_cols}
    ).reset_index()


def compute_animal_stats(data, group_cols, metric_cols,
                         animal_col='Animal Number'):
    """
    Compute mean and SEM at animal level (average within animal first,
    then across animals per treatment group).

    Parameters
    ----------
    data        : pd.DataFrame
    group_cols  : list of str — treatment group columns
    metric_cols : list of str — columns to compute stats on
    animal_col  : str — column identifying individual animals

    Returns
    -------
    animal_averages : pd.DataFrame — per-animal means
    treatment_stats : pd.DataFrame — per-treatment means and SEM
    """
    # Average within each animal
    animal_averages = data.groupby(
        [animal_col] + group_cols
    )[metric_cols].mean().reset_index()

    # Add sample count per animal
    animal_samples = data.groupby(animal_col).size().reset_index(
        name='Samples_per_Animal'
    )
    animal_averages = animal_averages.merge(
        animal_samples[['Animal Number', 'Samples_per_Animal']],
        on='Animal Number', how='left'
    )

    # Aggregate across animals per treatment
    treatment_stats = animal_averages.groupby(group_cols).agg(
        {col: ['mean', lambda x: x.std() / np.sqrt(len(x))]
         for col in metric_cols}
    ).reset_index()

    # Add animal count per treatment
    animal_count = animal_averages.groupby(group_cols)[animal_col].nunique(
    ).reset_index(name='Number_of_Animals')
    treatment_stats = treatment_stats.merge(animal_count, on=group_cols,
                                            how='left')

    return animal_averages, treatment_stats


def perform_anova_tukey(data, metric, group_cols):
    """
    Perform one-way ANOVA and Tukey HSD post-hoc test.

    Parameters
    ----------
    data       : pd.DataFrame
    metric     : str — column to test
    group_cols : list of str — columns defining treatment groups

    Returns
    -------
    anova_pvalue : float
    tukey_result : TukeyHSDResults object
    """
    groups       = [grp[metric].dropna()
                    for _, grp in data.groupby(group_cols)]
    anova_result = f_oneway(*groups)

    group_labels = data[group_cols].apply(
        lambda x: '-'.join(x.astype(str)), axis=1
    )
    tukey_result = pairwise_tukeyhsd(data[metric], group_labels)

    return anova_result.pvalue, tukey_result


def run_stats(data, group_cols, metric_cols, output_dir,
              label='sample'):
    """
    Run ANOVA + Tukey for all metrics and save results to CSV.

    Parameters
    ----------
    data        : pd.DataFrame
    group_cols  : list of str
    metric_cols : list of str
    output_dir  : str or Path
    label       : str — suffix for output filename (e.g. 'sample', 'animal')

    Returns
    -------
    dict — {metric: {'pvalue': float, 'tukey': TukeyHSDResults}}
    """
    output_dir = Path(output_dir)
    results    = {}

    out_path = output_dir / f'stats_{label}.csv'
    with open(out_path, 'w') as f:
        for metric in metric_cols:
            try:
                pvalue, tukey = perform_anova_tukey(data, metric, group_cols)
                results[metric] = {'pvalue': pvalue, 'tukey': tukey}
                f.write(f'Metric: {metric}\n')
                f.write(f'ANOVA p-value: {pvalue:.6f}\n')
                f.write(str(tukey.summary()))
                f.write('\n\n')
            except Exception as e:
                f.write(f'Metric: {metric} — ERROR: {e}\n\n')

    print(f'Stats saved to: {out_path}')
    return results


# ── Plotting ───────────────────────────────────────────────────────────────

def plot_groups(data, group_cols, metric, title='', level_type='sample',
                show=True, save_path=None):
    """
    Bar plot with SEM error bars and Tukey significance annotations.

    Significance brackets are drawn between pairs where Tukey rejects
    the null hypothesis (p < 0.05).

    Parameters
    ----------
    data       : pd.DataFrame
    group_cols : list of str — treatment group columns
    metric     : str — column to plot
    title      : str
    level_type : str — 'sample' or 'animal' (shown in plot title)
    show       : bool
    save_path  : str or Path or None

    Returns
    -------
    matplotlib.figure.Figure
    """
    fig = plt.figure(figsize=(10, 10))
    gs  = gridspec.GridSpec(2, 1, height_ratios=[4, 1])
    ax  = plt.subplot(gs[0])

    groups = []
    labels = []

    for key, group in data.groupby(group_cols):
        mean  = group[metric].mean()
        sem   = group[metric].std() / np.sqrt(len(group))
        label = '-'.join([str(k) for k in key]) \
                if isinstance(key, tuple) else str(key)
        ax.bar(label, mean, yerr=sem, label=label,
               capsize=4, edgecolor='black')
        groups.append(group[metric].values)
        labels.append(label)

    ax.set_ylabel(f'Mean {metric}')
    ax.set_title(
        f'{title}\n{metric} ({level_type} level)' if title
        else f'{metric} ({level_type} level)'
    )
    plt.xticks(rotation=45, ha='right')

    # Tukey significance brackets
    if len(groups) >= 2:
        try:
            group_labels = np.concatenate(
                [[lbl] * len(g) for lbl, g in zip(labels, groups)]
            )
            tukey = pairwise_tukeyhsd(np.concatenate(groups), group_labels)
            _add_significance_brackets(ax, labels, tukey)

            # Tukey table in lower panel
            ax2 = plt.subplot(gs[1])
            ax2.axis('off')
            ax2.text(0.5, 0.5, tukey.summary().as_text(),
                     ha='center', va='center', wrap=True, fontsize=7,
                     transform=ax2.transAxes)
        except Exception:
            pass

    plt.tight_layout()

    if save_path is not None:
        fig.savefig(str(save_path), dpi=150, bbox_inches='tight')

    if show:
        plt.show()

    return fig


def _add_significance_brackets(ax, labels, tukey_result):
    """
    Draw significance brackets above bars for Tukey-significant pairs.

    Parameters
    ----------
    ax           : matplotlib Axes
    labels       : list of str — group labels in bar plot order
    tukey_result : TukeyHSDResults
    """
    for row in tukey_result._results_table.data[1:]:
        group1, group2, _, _, _, _, reject = row
        if not reject:
            continue
        try:
            idx1 = labels.index(group1)
            idx2 = labels.index(group2)
            y_max = max(
                ax.patches[idx1].get_height(),
                ax.patches[idx2].get_height()
            )
            y_line = y_max + 0.05 * y_max
            ax.plot(
                [idx1, idx1, idx2, idx2],
                [y_line, y_line + 0.05 * y_max,
                 y_line + 0.05 * y_max, y_line],
                color='black'
            )
            ax.text(
                (idx1 + idx2) / 2, y_line + 0.1 * y_max,
                '*', ha='center', va='bottom',
                color='red', fontsize=20
            )
        except (ValueError, IndexError):
            pass


def plot_all_metrics(data, group_cols, metric_cols, output_dir,
                     level_type='sample', show=False):
    """
    Generate and save bar plots for all metrics.

    Parameters
    ----------
    data        : pd.DataFrame
    group_cols  : list of str
    metric_cols : list of str
    output_dir  : str or Path
    level_type  : str — 'sample' or 'animal'
    show        : bool — display plots interactively

    Returns
    -------
    list of Path — saved plot paths
    """
    output_dir = Path(output_dir)
    saved      = []

    for metric in metric_cols:
        try:
            save_path = output_dir / f'plot_{level_type}_{metric}.png'
            plot_groups(
                data, group_cols, metric,
                level_type=level_type,
                show=show,
                save_path=save_path
            )
            saved.append(save_path)
        except Exception as e:
            print(f'  Plot failed for {metric}: {e}')

    print(f'Saved {len(saved)} plots to {output_dir}')
    return saved


# ── Missing animal extrapolation ───────────────────────────────────────────

def extrapolate_missing_animals(summary_data, animal_stats,
                                treatment_data, metric_columns,
                                group_cols=None,
                                animal_col='Animal Number'):
    """
    Fill in missing animals with treatment group averages.

    Animals present in treatment_data but absent from summary_data
    are added with NaN values replaced by group means.

    Parameters
    ----------
    summary_data   : pd.DataFrame — per-image data
    animal_stats   : pd.DataFrame — per-animal averages
    treatment_data : pd.DataFrame — full animal list with treatment info
    metric_columns : list of str
    group_cols     : list of str or None — treatment group columns
    animal_col     : str

    Returns
    -------
    pd.DataFrame — summary_data with missing animals appended
    """
    if group_cols is None:
        group_cols = ['Factor Value: Hypergravity',
                      'Factor Value: Absorbed Dose']

    missing = treatment_data[
        ~treatment_data['Source Name'].isin(animal_stats[animal_col])
    ]

    for _, row in missing.iterrows():
        treatment_group = tuple(row[gc] for gc in group_cols)
        new_row         = pd.Series(index=summary_data.columns, dtype=object)
        new_row[animal_col] = row['Source Name']
        for gc, val in zip(group_cols, treatment_group):
            new_row[gc] = val

        for col in metric_columns:
            if col in animal_stats.columns:
                mask = True
                for gc, val in zip(group_cols, treatment_group):
                    mask = mask & (animal_stats[gc] == val)
                avg = animal_stats[mask][col].mean()
                new_row[col] = avg

        summary_data = pd.concat(
            [summary_data, new_row.to_frame().T], ignore_index=True
        )

    return summary_data
