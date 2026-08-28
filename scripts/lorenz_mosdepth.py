import argparse
import gc
import glob
import os
import pickle

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from lorenz_class import bamlorenzcoverage

# Calling variables from CLI 
parser = argparse.ArgumentParser()
parser.add_argument('--samples', nargs='+', required=True)
parser.add_argument('--control', required=True)
parser.add_argument('--output', required=True)
args = parser.parse_args()

# Obtaining variables
output_dir = args.output
control_bam = args.control

# hardcoded variables
EXOME_SIZE = 37453133
GENOME_SIZE = 3209286105
bed_file = '/media/genomed/DATA_15Tb/vzyrin/supporting_files/hg38/hg38_Twist_Bioscience_for_Illumina_Exome_2_5.bed'

# init job
b = bamlorenzcoverage()
os.makedirs(output_dir, exist_ok=True)


control_pkl_path = f'{output_dir}/CONTROL_lorenz.pkl'
if os.path.exists(control_pkl_path):
    print(f'  контроль уже посчитан, пропускаю: {control_pkl_path}')
    with open(control_pkl_path, 'rb') as f:
        control_data = pickle.load(f)
    lorenz_control_exome = control_data['exome']
    lorenz_control_genome = control_data['genome']
else:
    # EXOME CTRL
    print(f'Считаю контроль по экзому...')
    idx0, n0 = b.bam_file_to_idx_mosdepth(
        control_bam,
        prefix=f'{output_dir}/CONTROL_exome',
        # genome_size=EXOME_SIZE,
        bed_regions=bed_file,
    )
    lorenz_control_exome = b.estimate_lorenz_curves(idx0)
    print(f'  Gini (control) = {lorenz_control_exome["gini"]:.4f}')
    del idx0
    gc.collect()

    # GENOME CTRL
    print('Считаю контроль по всему геному...')
    idx0, n0 = b.bam_file_to_idx_mosdepth(
        control_bam,
        prefix=f'{output_dir}/CONTROL_genome',
        # genome_size=GENOME_SIZE,
    )
    lorenz_control_genome = b.estimate_lorenz_curves(idx0)
    print(f'  Gini (control, genome) = {lorenz_control_genome["gini"]:.4f}')
    del idx0
    gc.collect()

    # SAVE CONTROLS
    with open(control_pkl_path, 'wb') as f:
        pickle.dump({'exome': lorenz_control_exome, 'genome': lorenz_control_genome}, f)
    print(f'Сохранено: {control_pkl_path}')
    print(f'  exome  Gini: {lorenz_control_exome["gini"]:.4f}')
    print(f'  genome Gini: {lorenz_control_genome["gini"]:.4f}')


samples = {}
for bam_path in args.samples:
    # glob на случай если wildcard не раскрылся шеллом
    for resolved in (glob.glob(bam_path) or [bam_path]):
        label = os.path.splitext(os.path.basename(resolved))[0]
        samples[label] = resolved

all_results = {}
# CALCULATING
for label, bam_file in samples.items():
    print(f'\n===== {label} =====')

    pkl_path = f'{output_dir}/{label}_lorenz.pkl'
    if os.path.exists(pkl_path):
        print(f'  уже посчитано, пропускаю: {pkl_path}')
        with open(pkl_path, 'rb') as f:
            all_results[label] = pickle.load(f)
        continue

    # exome
    print('  считаю по экзому...')
    idx, n = b.bam_file_to_idx_mosdepth(
        bam_file,
        prefix=f'{output_dir}/{label}_exome',
        # genome_size=EXOME_SIZE,
        bed_regions=bed_file,
    )
    lc_exome = b.estimate_lorenz_curves(idx)
    print(f'    Gini (exome) = {lc_exome["gini"]:.4f}')
    del idx; gc.collect()

    # genome


    print('  считаю по всему геному...')
    idx, n = b.bam_file_to_idx_mosdepth(
        bam_file,
        prefix=f'{output_dir}/{label}_genome',
        # genome_size=GENOME_SIZE,
    )
    lc_genome = b.estimate_lorenz_curves(idx)
    print(f'    Gini (genome) = {lc_genome["gini"]:.4f}')
    del idx; gc.collect()

    # сохранить с копированием (НЕ ссылкой)
    all_results[label] = {
        'exome': dict(lc_exome),
        'genome': dict(lc_genome)
    }

    # на диск
    pkl_path = f'{output_dir}/{label}_lorenz.pkl'
    with open(pkl_path, 'wb') as f:
        pickle.dump(all_results[label], f)

    # верификация
    with open(pkl_path, 'rb') as f:
        check = pickle.load(f)
    assert check['exome']['gini'] == lc_exome['gini'], f'{label}: pkl записан криво!'
    print(f'  ✓ {label} сохранён и проверен')



# PLOTTING
for label, data in all_results.items():
    print(f'  рисую {label}')
    lc_exome = data['exome']
    lc_genome = data['genome']

    fig, ax = plt.subplots(figsize=(10, 10))

    # exome образца — красный
    sns.scatterplot(ax=ax, data=pd.DataFrame(lc_exome),
                x='fraction_reads', y='fraction_genome', color='red')
    sns.lineplot(ax=ax, data=pd.DataFrame(lc_exome),
                x='fraction_reads', y='fraction_genome', color='red')

    # genome образца — синий
  
    sns.scatterplot(ax=ax, data=pd.DataFrame(lc_genome),
                x='fraction_reads', y='fraction_genome', color='blue')
    sns.lineplot(ax=ax, data=pd.DataFrame(lc_genome),
                x='fraction_reads', y='fraction_genome', color='blue')

    # control exome — чёрный
    if lorenz_control_exome is not None:
        sns.lineplot(ax=ax, data=pd.DataFrame(lorenz_control_exome),
                     x='fraction_reads', y='fraction_genome',
                     color='black', linewidth=1)

    # control genome — тёмно-зелёный
    if lorenz_control_genome is not None:
        sns.lineplot(ax=ax, data=pd.DataFrame(lorenz_control_genome),
                     x='fraction_reads', y='fraction_genome',
                     color='purple', linewidth=1)

    # диагональ
    ax.axline((0, 0), (1, 1), color='green', linestyle='-.', linewidth=2)

    # подписи
    y = 1.00
    ax.text(x=0, y=y, s=f'Gini (exome) = {lc_exome["gini"]:.4f}', color='red'); y -= 0.05
    ax.text(x=0, y=y, s=f'Gini (genome) = {lc_genome["gini"]:.4f}', color='blue'); y -= 0.05

    if lorenz_control_exome is not None:
        ax.text(x=0, y=y, s=f'Gini (ctrl exome) = {lorenz_control_exome["gini"]:.4f}', color='black'); y -= 0.05
    if lorenz_control_genome is not None:
        ax.text(x=0, y=y, s=f'Gini (ctrl genome) = {lorenz_control_genome["gini"]:.4f}', color='darkgreen'); y -= 0.05

    exomcover = round(100 * lc_exome['total_covered_positions_of_genome'] / EXOME_SIZE, 1)
    ax.text(x=0, y=y, s=f'coverage exome 2.5 sites = {exomcover}%', color='red'); y -= 0.05
   
    genomecover = round(100 * lc_genome['total_covered_positions_of_genome'] / GENOME_SIZE, 1)
    ax.text(x=0, y=y, s=f'coverage full genome = {genomecover}%', color='blue')

    ax.set_title(f'Lorenz curve — {label}')
    ax.set_xlabel('Fraction sequenced bases')
    ax.set_ylabel('Fraction covered genome')

    plt.tight_layout()
    plt.savefig(f'{output_dir}/{label}.png', dpi=150)
    plt.savefig(f'{output_dir}/{label}.svg')
    plt.close(fig)

print('готово')




# CSV
rows = []
for sample, data in all_results.items():
    for seq_type in ['exome', 'genome']:
        if seq_type in data:
            rows.append({
                'sample': sample,
                'type': seq_type,
                'gini': data[seq_type]['gini'],
                'covered_positions': data[seq_type]['total_covered_positions_of_genome'],
                'sequenced_bases': data[seq_type]['total_sequenced_bases'],
            })

results = pd.DataFrame(rows)

control_rows = pd.DataFrame({
    'sample': ['lorenz_control_exome', 'lorenz_control_genome'],
    'type': ['control', 'control'],
    'gini': [lorenz_control_exome['gini'], lorenz_control_genome['gini']],
    'covered_positions': [lorenz_control_exome['total_covered_positions_of_genome'], lorenz_control_genome['total_covered_positions_of_genome']],
    'sequenced_bases': [lorenz_control_exome['total_sequenced_bases'], lorenz_control_genome['total_sequenced_bases']],
})

results = pd.concat([results, control_rows], ignore_index=True)
results.to_csv(f'{output_dir}/roc_summary.csv', index=False)
