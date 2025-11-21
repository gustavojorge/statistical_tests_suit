#!/usr/bin/env python3
"""
Gera CSV com informações de budget e paths dos arquivos para cada cenário.
Colunas: Instance, OFE_Evaluations, Budget_Raw, Budget_Floor, MOEAD_Path, COMOLSD_Path, NSGA2_Path
"""

import os
import sys
import pandas as pd
from pathlib import Path

if len(sys.argv) < 4:
    print("Uso: python3 build_budget_table.py <scenario_root> <walk_type> <scenario_name>")
    sys.exit(1)

scenario_root = Path(sys.argv[1])
walk_type = sys.argv[2]
scenario_name = sys.argv[3]

TOTAL_EVAL = 1000000
STEP = 100000
ROOT_DIR = scenario_root.parent.parent.parent.parent  # Volta para o diretório raiz

def get_eval_feat(inst, walk, scen):
    """Obtém eval_feat a partir do arquivo ofe_XXXX.csv"""
    path = ROOT_DIR / "meta_features" / "dataset" / inst / "pareto_based" / walk / scen
    if path.exists():
        ofe_files = list(path.glob("ofe_*.csv"))
        if ofe_files:
            ofe_file = ofe_files[0]
            base = ofe_file.stem  # ofe_XXXX
            num = base.split('_')[1]
            return int(num)
    return None

def compute_budget_file(inst, alg, diff_eval):
    """Calcula budget (arquivo alvo) com fallback"""
    raw_floor = (diff_eval // STEP) * STEP
    if raw_floor < STEP:
        raw_floor = STEP
    if raw_floor > TOTAL_EVAL:
        raw_floor = TOTAL_EVAL
    
    # Tenta raw_floor, senão fallback decrescente
    candidate = raw_floor
    while candidate >= STEP:
        file_path = ROOT_DIR / "algorithm_results" / alg / inst / "1" / f"{inst}_{alg.lower()}_{candidate}.txt"
        if file_path.exists():
            return candidate, str(file_path)
        candidate -= STEP
    
    return None, ""

def short_alg(alg):
    """Normaliza nome curto do algoritmo"""
    mapping = {"MOEAD": "moead", "COMOLSD": "comolsd", "NSGA2": "nsga2"}
    return mapping.get(alg, "unknown")

# Lê lista de instâncias processadas
processed_instances_file = scenario_root / "analysis" / "processed_instances.txt"
if not processed_instances_file.exists():
    print(f"Erro: Arquivo de instâncias processadas não encontrado: {processed_instances_file}")
    sys.exit(1)

with open(processed_instances_file, 'r') as f:
    instances = [line.strip() for line in f if line.strip()]

results = []

for inst in instances:
    eval_feat = get_eval_feat(inst, walk_type, scenario_name)
    if eval_feat is None:
        print(f"Aviso: eval_feat não encontrado para instância {inst}")
        continue
    
    budget_raw = TOTAL_EVAL - eval_feat
    if budget_raw < 0:
        budget_raw = TOTAL_EVAL
    
    # Calcula budget e paths para cada algoritmo
    budgets = {}
    paths = {}
    
    for alg in ["MOEAD", "COMOLSD", "NSGA2"]:
        budget, path = compute_budget_file(inst, alg, budget_raw)
        budgets[alg] = budget if budget else "N/A"
        paths[alg] = path if path else "N/A"
    
    # Usar o budget floor do primeiro algoritmo que encontrou arquivo (assumindo que todos usam o mesmo)
    budget_floor = next((b for b in budgets.values() if b != "N/A"), "N/A")
    
    results.append({
        "Instance": inst,
        "OFE_Evaluations": eval_feat,
        "Budget_Raw": budget_raw,
        "Budget_Floor": budget_floor,
        "MOEAD_Path": paths["MOEAD"],
        "COMOLSD_Path": paths["COMOLSD"],
        "NSGA2_Path": paths["NSGA2"]
    })

# Cria DataFrame e salva CSV
if results:
    df = pd.DataFrame(results)
    output_file = scenario_root / "budget_info.csv"
    df.to_csv(output_file, index=False)
    print(f"Budget table generated: {output_file}")
else:
    print("Nenhum resultado processado.")