#!/bin/bash
# Executa a mesma pipeline de indicadores/estatísticas que run_analysis.sh
# porém ajustando o número de avaliações (budget) de acordo com as meta-features
# coletadas em meta_features/dataset/<instancia>/pareto_based/(adaptative_walk|random_walk)/<cenario>/ofe_XXXX.csv
# Para cada cenário (5 adaptative_walk + 25 random_walk) criaremos uma árvore
# em: Analysis/pareto_based/<tipo_walk>/<cenario>/ com:
#   pareto_union/{MOEAD,COMOLSD,NSGA2}
#   logs/
#   analysis/<instancia>/(utils, hypervolume, epsilon_additive, igd, kruskal, mann_whitney)
# O arquivo de resultados de cada execução do algoritmo será escolhido com base em:
#   eval_feat = número dentro de ofe_XXXX.csv
#   diff = 1_000_000 - eval_feat
#   budget = floor(diff para múltiplo de 100000) limitado ao intervalo [100000,1000000]
#   arquivo: <instancia>_<algoritmo>_<budget>.txt
# Se não existir exatamente este arquivo, faz fallback para o maior múltiplo de 100000
# abaixo até encontrar um existente.

set -euo pipefail

ROOT_DIR=$(dirname "$PWD")
PYTHON_CMD="python3"
TOTAL_EVAL=1000000
STEP=100000

INSTANCES_FILE="$ROOT_DIR/src/instances.txt"
INSTANCES=()
if [ -s "$INSTANCES_FILE" ]; then
  echo "[READING INSTANCES]"
  while IFS= read -r line; do
    line="${line%$'\r'}"
    [ -n "$line" ] && INSTANCES+=("$line")
  done < "$INSTANCES_FILE"
else
  echo "[Empty instance file. Processing all instances from algorithm_results]."
  for algorithm_dir in "$ROOT_DIR"/algorithm_results/*; do
    [ -d "$algorithm_dir" ] || continue
    for instance_dir in "$algorithm_dir"/*; do
      [ -d "$instance_dir" ] || continue
      instance_name=$(basename "$instance_dir")
      if [[ ! " ${INSTANCES[*]} " =~ " ${instance_name} " ]]; then
        INSTANCES+=("$instance_name")
      fi
    done
  done
fi

# Lista de cenários a partir da árvore real das meta_features (garante sincronização)
ADAPTATIVE_SCENARIOS=(r0.05 r0.1 r0.25 r0.5 r1.0)
RANDOM_SCENARIOS=(l5_r0.05 l5_r0.1 l5_r0.25 l5_r0.5 l5_r1.0 \
                  l10_r0.05 l10_r0.1 l10_r0.25 l10_r0.5 l10_r1.0 \
                  l25_r0.05 l25_r0.1 l25_r0.25 l25_r0.5 l25_r1.0 \
                  l50_r0.05 l50_r0.1 l50_r0.25 l50_r0.5 l50_r1.0 \
                  l100_r0.05 l100_r0.1 l100_r0.25 l100_r0.5 l100_r1.0)

# Função para obter eval_feat a partir do arquivo ofe_XXXX.csv
get_eval_feat() { # instancia, tipo_walk, cenario
  local inst="$1"; local walk="$2"; local scen="$3"
  local path="$ROOT_DIR/meta_features/dataset/$inst/pareto_based/$walk/$scen"
  if [ -d "$path" ]; then
    local ofe_file=$(ls "$path"/ofe_*.csv 2>/dev/null | head -n1 || true)
    if [ -n "$ofe_file" ]; then
      local base=$(basename "$ofe_file") # ofe_XXXX.csv
      local num=${base#ofe_}; num=${num%.csv}
      echo "$num"
      return 0
    fi
  fi
  echo "" # vazio se não encontrado
}

# Calcula budget (arquivo alvo) com fallback
compute_budget_file() { # instancia, algoritmo, diff
  local inst="$1"; local alg="$2"; local diff_eval="$3"
  local raw_floor=$(( (diff_eval / STEP) * STEP ))
  [ $raw_floor -lt $STEP ] && raw_floor=$STEP
  [ $raw_floor -gt $TOTAL_EVAL ] && raw_floor=$TOTAL_EVAL

  # Tenta raw_floor, senão fallback decrescente
  local candidate=$raw_floor
  while [ $candidate -ge $STEP ]; do
    local file="$ROOT_DIR/algorithm_results/$alg/$inst/1/${inst}_$(echo $alg | tr 'A-Z' 'a-z')_${candidate}.txt"
    # Usa execução 1 só para testar existência; assumimos que se existe em 1 existe nos demais 1..20.
    if [ -f "$file" ]; then
      echo "$candidate"
      return 0
    fi
    candidate=$((candidate - STEP))
  done
  echo "" # falhou
}

# Normaliza nome curto do algoritmo para formar parte do arquivo
short_alg() { # algoritmo dir name -> token no nome
  local a="$1"
  case "$a" in
    MOEAD) echo "moead";;
    COMOLSD) echo "comolsd";;
    NSGA2) echo "nsga2";;
    *) echo "unknown";;
  esac
}

# Pipeline por cenário
process_scenario() { # walk_type adaptative_walk|random_walk, scenario_name
  local walk_type="$1"; local scenario="$2"
  echo "====================[ Scenario: $walk_type / $scenario ]===================="
  local SCENARIO_ROOT="$ROOT_DIR/Analysis/pareto_based/$walk_type/$scenario"
  mkdir -p "$SCENARIO_ROOT/pareto_union/MOEAD" "$SCENARIO_ROOT/pareto_union/COMOLSD" "$SCENARIO_ROOT/pareto_union/NSGA2" "$SCENARIO_ROOT/logs"

  for inst in "${INSTANCES[@]}"; do
    local eval_feat=$(get_eval_feat "$inst" "$walk_type" "$scenario")
    if [ -z "$eval_feat" ]; then
      echo "[WARN] Instance $inst missing ofe file for $walk_type/$scenario; skipping instance." | tee -a "$SCENARIO_ROOT/logs/warnings.log"
      continue
    fi
    local diff=$(( TOTAL_EVAL - eval_feat ))
    [ $diff -lt 0 ] && diff=$TOTAL_EVAL

    # Determina budget existente para cada algoritmo (pode diferir se algum arquivo faltar)
    declare -A BUDGET
    for ALG in MOEAD COMOLSD NSGA2; do
      local budget=$(compute_budget_file "$inst" "$ALG" "$diff")
      if [ -z "$budget" ]; then
        echo "[WARN] No available file for instance $inst algorithm $ALG diff=$diff; skipping this algorithm." | tee -a "$SCENARIO_ROOT/logs/warnings.log"
        continue
      fi
      BUDGET[$ALG]=$budget
    done

    echo "--- [Instance $inst | eval_feat=$eval_feat | diff=$diff | budgets: MOEAD=${BUDGET[MOEAD]:-NA} COMOLSD=${BUDGET[COMOLSD]:-NA} NSGA2=${BUDGET[NSGA2]:-NA}]"

    mkdir -p "$SCENARIO_ROOT/analysis/$inst/utils" \
             "$SCENARIO_ROOT/analysis/$inst/hypervolume" \
             "$SCENARIO_ROOT/analysis/$inst/epsilon_additive" \
             "$SCENARIO_ROOT/analysis/$inst/igd" \
             "$SCENARIO_ROOT/analysis/$inst/mann_whitney" \
             "$SCENARIO_ROOT/analysis/$inst/kruskal"

    # Concatena execuções conforme budget de cada algoritmo
    for ALG in MOEAD COMOLSD NSGA2; do
      local budget=${BUDGET[$ALG]:-}
      [ -z "$budget" ] && continue
      local token=$(short_alg "$ALG")
      local union_file="$SCENARIO_ROOT/pareto_union/$ALG/${inst}_union_pareto_file.out"
      # Evita crescimento infinito se script for reexecutado
      rm -f "$union_file"
      for run in {1..20}; do
        local f="$ROOT_DIR/algorithm_results/$ALG/$inst/$run/${inst}_${token}_${budget}.txt"
        if [ -f "$f" ]; then
          cat "$f" >> "$union_file"
          echo "" >> "$union_file"
        else
          echo "[WARN] Missing file: $f" | tee -a "$SCENARIO_ROOT/logs/warnings.log"
        fi
      done
    done

    # Cria inputBound.in juntando os três arquivos de união
    cat "$SCENARIO_ROOT/pareto_union/MOEAD/${inst}_union_pareto_file.out" \
        "$SCENARIO_ROOT/pareto_union/COMOLSD/${inst}_union_pareto_file.out" \
        "$SCENARIO_ROOT/pareto_union/NSGA2/${inst}_union_pareto_file.out" \
        > "$SCENARIO_ROOT/analysis/$inst/utils/inputBound.in"

    # Bound
    "$ROOT_DIR"/src/bin/bound "$ROOT_DIR"/src/utils/bound/bound_param.txt \
      "$SCENARIO_ROOT/analysis/$inst/utils/inputBound.in" \
      "$SCENARIO_ROOT/analysis/$inst/utils/bound.out"

    # Normalize para cada algoritmo se union não estiver vazio
    for ALG in MOEAD COMOLSD NSGA2; do
      local token=$(short_alg "$ALG")
      local union_file="$SCENARIO_ROOT/pareto_union/$ALG/${inst}_union_pareto_file.out"
      [ -s "$union_file" ] || continue
      "$ROOT_DIR"/src/bin/normalize "$ROOT_DIR"/src/utils/normalize/normalize_param.txt \
        "$SCENARIO_ROOT/analysis/$inst/utils/bound.out" \
        "$union_file" \
        "$SCENARIO_ROOT/analysis/$inst/utils/${token}_normalizado.out"
    done

    # Filter - monta inputFilter somente com arquivos existentes
    rm -f "$SCENARIO_ROOT/analysis/$inst/utils/inputFilter.in"
    for token in moead comolsd nsga2; do
      local nf="$SCENARIO_ROOT/analysis/$inst/utils/${token}_normalizado.out"
      [ -s "$nf" ] && cat "$nf" >> "$SCENARIO_ROOT/analysis/$inst/utils/inputFilter.in"
    done
    "$ROOT_DIR"/src/bin/filter "$ROOT_DIR"/src/utils/filter/filter_param.txt \
      "$SCENARIO_ROOT/analysis/$inst/utils/inputFilter.in" \
      "$SCENARIO_ROOT/analysis/$inst/reference_set.out"

    # Hypervolume / Epsilon / IGD (usa apenas arquivos normalizados existentes)
    for token in moead comolsd nsga2; do
      local nf="$SCENARIO_ROOT/analysis/$inst/utils/${token}_normalizado.out"
      [ -s "$nf" ] || continue
      "$ROOT_DIR"/src/bin/hyp_ind "$ROOT_DIR"/src/indicators/hypervolume/hyp_ind_param_NORM.txt "$nf" "$SCENARIO_ROOT/analysis/$inst/reference_set.out" "$SCENARIO_ROOT/analysis/$inst/hypervolume/HV_${token}.out"
      echo "" >> "$SCENARIO_ROOT/analysis/$inst/hypervolume/HV_${token}.out"
      "$ROOT_DIR"/src/bin/eps_ind "$ROOT_DIR"/src/indicators/additive_epsilon/eps_ind_param.txt "$nf" "$SCENARIO_ROOT"/analysis/$inst/reference_set.out "$SCENARIO_ROOT/analysis/$inst/epsilon_additive/esp_ad_${token}.out"
      echo "" >> "$SCENARIO_ROOT/analysis/$inst/epsilon_additive/esp_ad_${token}.out"
      "$PYTHON_CMD" "$ROOT_DIR"/src/indicators/igd/igd.py "$nf" "$SCENARIO_ROOT/analysis/$inst/reference_set.out" "$SCENARIO_ROOT/analysis/$inst/igd/IGD_${token}.out"
    done

    # Kruskal-Wallis (só se houver ao menos dois algoritmos para comparar)
    hv_in="$SCENARIO_ROOT/analysis/$inst/kruskal/hv_kruskal.in"; rm -f "$hv_in"
    eps_in="$SCENARIO_ROOT/analysis/$inst/kruskal/eps_kruskal.in"; rm -f "$eps_in"
    igd_in="$SCENARIO_ROOT/analysis/$inst/kruskal/igd_kruskal.in"; rm -f "$igd_in"
    for token in moead comolsd nsga2; do
      [ -s "$SCENARIO_ROOT/analysis/$inst/hypervolume/HV_${token}.out" ] && cat "$SCENARIO_ROOT/analysis/$inst/hypervolume/HV_${token}.out" >> "$hv_in"
      [ -s "$SCENARIO_ROOT/analysis/$inst/epsilon_additive/esp_ad_${token}.out" ] && cat "$SCENARIO_ROOT/analysis/$inst/epsilon_additive/esp_ad_${token}.out" >> "$eps_in"
      [ -s "$SCENARIO_ROOT/analysis/$inst/igd/IGD_${token}.out" ] && cat "$SCENARIO_ROOT/analysis/$inst/igd/IGD_${token}.out" >> "$igd_in"
    done
    for item in hv eps igd; do
      local in_file="$SCENARIO_ROOT/analysis/$inst/kruskal/${item}_kruskal.in"
      [ -s "$in_file" ] || continue
      "$ROOT_DIR"/src/bin/kruskal-wallis "$in_file" "$ROOT_DIR"/src/indicators/kruskal/kruskalparam.txt "$SCENARIO_ROOT/analysis/$inst/kruskal/${item}_saidakruskal.out" >> "$SCENARIO_ROOT/logs/log_${item}_kruskal.txt" 2>&1 || true
      echo "" >> "$SCENARIO_ROOT/logs/log_${item}_kruskal.txt"
    done

  done # instancia

  # Salva lista de instâncias processadas por cenário
  printf "%s\n" "${INSTANCES[@]}" > "$SCENARIO_ROOT/analysis/processed_instances.txt"

  # Gera tabela comparativa para este cenário (usando build_comparative_table.py)
  echo "- [GENERATING] Comparative table for $walk_type/$scenario"
  "$PYTHON_CMD" "$ROOT_DIR"/src/build_comparative_table.py "$SCENARIO_ROOT/analysis"
  
  # Gera tabela de informações de budget para este cenário
  echo "- [GENERATING] Budget info table for $walk_type/$scenario"
  "$PYTHON_CMD" "$ROOT_DIR"/src/build_budget_table.py "$SCENARIO_ROOT" "$walk_type" "$scenario"
}

# Execução principal
for scen in "${ADAPTATIVE_SCENARIOS[@]}"; do
  process_scenario adaptative_walk "$scen"
done
for scen in "${RANDOM_SCENARIOS[@]}"; do
  process_scenario random_walk "$scen"
done

echo "\n[DONE] All scenarios processed. Root: $ROOT_DIR/Analysis"
