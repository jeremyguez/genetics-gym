# Sourced by every stage: the model's bundle view, cache and tools. MODEL, W, ROOT and GCS come from runner.sh.
case "$MODEL" in
  baseline)        SUFFIX="";                 DENOVO="" ;;                # the manuscript's expected counts
  plateau_ridge)   SUFFIX="_ridge";           DENOVO="_ridge" ;;          # lines x regional rate
  sat_ridge)       SUFFIX="_sat_ridge";       DENOVO="_ridge" ;;          # two exponentials x regional rate
  sat_ridge_strat) SUFFIX="_sat_ridge_strat"; DENOVO="_ridge" ;;          # ... with the missense stratification
  cap_ridge)       SUFFIX="_cap_ridge";       DENOVO="_ridge" ;;          # one exponential with a ceiling x regional rate
  cap_ridge_strat) SUFFIX="_cap_ridge_strat"; DENOVO="_ridge" ;;          # ... with the missense stratification
  *) echo "unknown model $MODEL"; exit 2 ;;
esac
export PYTHONPATH=$ROOT/genetics-gym/src
export GGYM_DATA=$W/bundle GGYM_CACHE=$W/cache GGYM_PAPER_METHODS=all
PY=~/venv/bin/python
GG=~/venv/bin/ggym
NT=$(( $(nproc) - 4 ))
MEM=$(( $(free -g | awk '/Mem:/ {print $2}') * 85 / 100 ))G
P=$ROOT/code/payload
