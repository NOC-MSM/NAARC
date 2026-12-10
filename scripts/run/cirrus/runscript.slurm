#!/bin/bash
#SBATCH --job-name=NAARC
#SBATCH --time=00:20:00
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH --account=n01-CLASS
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --distribution=block:cyclic

#SBATCH --nodes=3
#SBATCH --ntasks-per-core=1

set -u

display_usage() {
   cat <<EOF

  Runscript: NAARC on Cirrus
  *******************************************

  usage: ${0##*/} -y year -s spin

  flags:  -y first year to be run
          -s spin cycle (only valid for first year of the run)
          -h display this help message

EOF
}

YEAR=""
SPIN=""

for arg in "$@"; do
   if [[ "$arg" == "--help" ]]; then
      display_usage
      exit 0
   fi
done

while getopts ":y:s:h" option; do
   case "${option}" in
      y) YEAR="${OPTARG}" ;;
      s) SPIN="${OPTARG}" ;;
      h) display_usage; exit 0 ;;
      :) echo "Error: -${OPTARG} requires an argument." >&2; display_usage; exit 1 ;;
      *) echo "Error: unknown option -${OPTARG}." >&2; display_usage; exit 1 ;;
   esac
done

if [[ -z "$YEAR" || -z "$SPIN" ]]; then
   echo "Error: both -y <year> and -s <spin> are required." >&2
   display_usage
   exit 1
fi

if ! [[ "$YEAR" =~ ^-?[0-9]+$ && "$SPIN" =~ ^-?[0-9]+$ ]]; then
   echo "Error: -y ($YEAR) and -s ($SPIN) must be integers." >&2
   exit 1
fi

export YEAR SPIN
echo "Starting runscript: YEAR=${YEAR} SPIN=${SPIN}"

#################### nemo runscript options ############################
# For info on the parameters see namelist_ref                          #
########################################################################
rn_rdt=300          ; ln_zps='.false.'       ; ln_tmx_itf='.false.'
ln_bt_auto='.true.' ; rn_bt_cmax=0.8         ; nn_baro=30
nn_mxlice=2         ; nn_z0_ice=1            ; ln_rnf_new='.false.'
ln_rstdate='.true.' ; ln_shlat2d='.true.'    ; nn_diaharm=1991
rn_Cd0=2.5e-3       ; ln_loglayer='.true.'   ; ln_tide='.true.'
ln_boost='.true.'   ; ln_gls='.true.'        ; ln_int_wave_drag='.false.'
ln_hpg_djc='.true.' ; ln_calc_tdiss='.false.'; ln_crt_fbk='.false.'
ln_frm_drg='.false.'; rn_frm_ht0=0.0         ; ln_cdmin2d='.true.'
########################################################################


#################### runscript options #################################
# Controls for the simulation                                          #
########################################################################
ln_spin='.false.'     # Do we require a spin up phase for the ice
nn_spin=-1            # How many years spin up
year_st=1979          # Start year of the simulation (remains constant)
year_en=1979          # End year of this job submission
offset=0              # If rdt has changed, an offset to nn_it000 is needed
nn_spin_cycle=$SPIN   # Change to nn_spin+1 if year is .gt. year_st
year=$YEAR            # Change if starting job part way through simulation

# Resource layout per simulation member
cores_per_node=288    # Physical cores per compute node
nnodes_xios=1         # Dedicated XIOS nodes per member (>0), or 0 to spread XIOS across all nodes
nxios=32              # Number of XIOS servers per member

# Post-processing / chaining / tuning toggles
ln_zip='.false.'      # Submit zip/rebuild job after each year
ln_resubmit='.false.' # Resubmit this runscript if year <= year_en
ln_cxi_tune='.false.' # Enable libfabric CXI overrides (buffer scaling + disable optimized MRs)

# Ensemble members as {EXP_NAME:NZ}
# Single entry runs in current directory; >1 entries run in ../ENS_<EXP_NAME>
ARRAY=(
   "NAARC:75"
)
########################################################################


########################################################################
#                No need to edit below this line                       #
########################################################################

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
IS_ENSEMBLE=false
if (( ${#ARRAY[@]} > 1 )); then
   IS_ENSEMBLE=true
fi

get_run_dir() {
   local nam="$1"
   if [[ "$IS_ENSEMBLE" == "true" ]]; then
      echo "${SUBMIT_DIR}/../ENS_${nam}"
   else
      echo "${SUBMIT_DIR}"
   fi
}

run_nemo() {
   local nnodes=${1:-${SLURM_JOB_NUM_NODES:?SLURM_JOB_NUM_NODES not set}}
   local n_xios_nodes=${2:?need number of XIOS nodes (0 to spread across all nodes)}
   local n_xios_procs=${3:?need number of XIOS servers}

   if (( n_xios_nodes < 0 || n_xios_procs < 1 )); then
      echo "run_nemo: XIOS nodes (${n_xios_nodes}) must be >= 0 and servers (${n_xios_procs}) >= 1" >&2
      return 1
   fi

   if (( n_xios_nodes == 0 )); then
      # Spread / co-located mode: distribute XIOS servers evenly across all nodes via --multi-prog
      local total_tasks=$(( nnodes * cores_per_node ))
      local ntasks_nemo=$(( total_tasks - n_xios_procs ))
      if (( ntasks_nemo < 1 )); then
         echo "run_nemo: nxios (${n_xios_procs}) must be less than total cores (${total_tasks})" >&2
         return 1
      fi

      local base_xios=$(( n_xios_procs / nnodes ))
      local rem_xios=$(( n_xios_procs % nnodes ))
      local mpmd_conf="mpmd_${SLURM_JOB_ID:-$$}.conf"
      : > "$mpmd_conf"

      local n x_cnt start_r x_end n_start end_r
      for (( n = 0; n < nnodes; n++ )); do
         x_cnt=$(( base_xios + (n < rem_xios ? 1 : 0) ))
         start_r=$(( n * cores_per_node ))
         end_r=$(( start_r + cores_per_node - 1 ))
         if (( x_cnt > 0 )); then
            x_end=$(( start_r + x_cnt - 1 ))
            echo "${start_r}-${x_end} ./xios_server.exe" >> "$mpmd_conf"
         fi
         n_start=$(( start_r + x_cnt ))
         if (( n_start <= end_r )); then
            echo "${n_start}-${end_r} ./nemo" >> "$mpmd_conf"
         fi
      done

      echo "run_nemo (spread): nodes=${nnodes} nxios=${n_xios_procs} nemo_tasks=${ntasks_nemo} conf=${mpmd_conf}"

      srun --mem=0 --hint=nomultithread --distribution=block:cyclic \
           --cpu-bind=verbose,cores --mem-bind=none \
           --nodes="${nnodes}" --ntasks="${total_tasks}" --ntasks-per-node="${cores_per_node}" \
           --multi-prog "${mpmd_conf}"
   else
      # Dedicated XIOS nodes mode
      local nnodes_nemo=$(( nnodes - n_xios_nodes ))
      local ntasks_nemo=$(( nnodes_nemo * cores_per_node ))
      local xios_per_node=$(( (n_xios_procs + n_xios_nodes - 1) / n_xios_nodes ))   # ceiling division

      if (( nnodes_nemo < 1 )); then
         echo "run_nemo: XIOS nodes (${n_xios_nodes}) must be less than member nodes (${nnodes})" >&2
         return 1
      fi

      echo "run_nemo (dedicated): total_nodes=${nnodes} xios_nodes=${n_xios_nodes} nxios=${n_xios_procs} (per_node=${xios_per_node}) nemo_nodes=${nnodes_nemo} nemo_tasks=${ntasks_nemo}"

      srun --mem=0 --hint=nomultithread --distribution=block:cyclic \
           --cpu-bind=verbose,cores --mem-bind=none \
           --het-group=0 --nodes="${n_xios_nodes}" --ntasks="${n_xios_procs}" --ntasks-per-node="${xios_per_node}" ./xios_server.exe \
           : --het-group=1 --nodes="${nnodes_nemo}" --ntasks="${ntasks_nemo}" --ntasks-per-node="${cores_per_node}" ./nemo
   fi
}

# Derived NEMO namelist options
if [[ "$ln_frm_drg" == ".false." ]]; then
   ln_cst_drg='.true.'
else
   ln_cst_drg='.false.'
fi

if [[ "$ln_zps" == ".true." ]]; then
   ln_trabbl='.true.'
   ln_traldf_triads='.false.'
   ln_traldf_hor='.false.'
   ln_traldf_iso='.true.'
   ln_hpg_prj='.false.'
   ln_hpg_sco='.true.'
   ln_hpg_djc='.false.'
else
   ln_trabbl='.false.'
   ln_traldf_triads='.true.'
   ln_traldf_hor='.false.'
   ln_traldf_iso='.false.'
   if [[ "$ln_hpg_djc" == ".true." ]]; then
      ln_hpg_prj='.false.'
   else
      ln_hpg_prj='.true.'
   fi
   ln_hpg_sco='.false.'
fi

if [[ "$ln_tide" == ".true." ]]; then
   nn_dyn2d_dta=3
else
   nn_dyn2d_dta=1
fi

if [[ "$ln_loglayer" == ".true." ]]; then
   ln_non_lin='.false.'
else
   ln_non_lin='.true.'
fi

if [[ "$ln_gls" == ".true." ]]; then
   ln_tke='.false.'
   ln_zdfevd='.false.'
else
   ln_tke='.true.'
   ln_zdfevd='.true.'
fi

if [[ "$ln_rnf_new" == ".true." ]]; then
   sn_rnf="'eORCA12_rivers',24,'rorunoff',.false.,.false.,'yearly'"
   sn_cnf="'JRA55_eORCA12coef'   ,       -12.        , 'socoefr',   .false.   , .true. , 'yearly'"
else
   sn_rnf="'runoff_1m_nomask',-1,'sornficb',.true.,.true.,'yearly'"
   sn_cnf="'runoff_1m_nomask'   ,       -12.        , 'socoefr',   .false.   , .true. , 'yearly'"
fi

# Validate node allocation across ensemble members
total_nodes="${SLURM_JOB_NUM_NODES:-${SLURM_NNODES:-0}}"
n_members=${#ARRAY[@]}
if (( total_nodes < 1 || total_nodes % n_members != 0 )); then
   echo "Error: total_nodes (${total_nodes}) must be a positive multiple of ensemble size (${n_members})." >&2
   exit 1
fi
nodes_per_member=$(( total_nodes / n_members ))
echo "SLURM nodes=${total_nodes}, members=${n_members}, nodes_per_member=${nodes_per_member}, ensemble=${IS_ENSEMBLE}"

. XXX_ENV_XXX

export LD_LIBRARY_PATH="${CRAY_LD_LIBRARY_PATH:-}:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1

# Unrestrict stack size (important for Fortran / NEMO)
ulimit -s unlimited

# ----------------------------------------------------------------------
# Cray-MPICH & HPE Slingshot (libfabric CXI) communication tuning
# Verify supported vars on Cirrus with: fi_info -p cxi -e / man intro_mpi
# Note: Cirrus defaults already set FI_CXI_RX_MATCH_MODE=hybrid and
#       FI_CXI_RDZV_THRESHOLD=16384.
# ----------------------------------------------------------------------
# Intra-node single-copy mode: XPMEM (default), CMA, or NONE (fallback if attach faults occur)
export MPICH_SMP_SINGLE_COPY_MODE=XPMEM
export MPICH_SMP_SINGLE_COPY_SIZE=16384

# Establish OFI connections during MPI_Init to avoid on-demand connection storms
export MPICH_OFI_STARTUP_CONNECT=1
export MPICH_COLL_OPT_ON=1

# Opt-in libfabric CXI stability overrides (monitor node memory at 288 ranks/node)
if [[ "$ln_cxi_tune" == ".true." ]]; then
   export FI_CXI_OPTIMIZED_MRS=false
   export FI_CXI_DEFAULT_RX_SIZE=131072
   export FI_CXI_OFLOW_BUF_COUNT=64
   export FI_CXI_OFLOW_BUF_SIZE=16777216
   export FI_CXI_CQ_FILL_PERCENT=95
fi

nn_jpni=-1
nn_jpnj=-1

nextyear="true"

while (( year <= year_en )) && [[ "$nextyear" == "true" ]]; do

   echo "=== Year ${year} (spin cycle ${nn_spin_cycle}) ==="
   cd "${SUBMIT_DIR}" || exit 1

   # ------------------------------------------------------------------
   # 1. Generate namelists for each member
   # ------------------------------------------------------------------
   for ens in "${ARRAY[@]}"; do
      nam="${ens%%:*}"
      run_dir=$(get_run_dir "$nam")

      if [[ ! -d "$run_dir" ]]; then
         echo "Error: run directory does not exist: ${run_dir}" >&2
         exit 1
      fi

      if (( year == nn_diaharm )) && [[ "$ln_tide" == ".true." ]]; then
         ln_diaharm='.true.'
      else
         ln_diaharm='.false.'
      fi

      nn_itend=$(./end_time_step "$year" "$rn_rdt" "$year_st")
      nn_itend=$(( nn_itend + offset ))

      if (( year == year_st )); then
         nn_it000=1
         rs0=$(printf "%08d" "$nn_itend")
         if (( nn_spin_cycle == 1 )) || [[ "$ln_spin" == ".false." ]]; then
            ln_rstart='.false.'
            ln_tide_ramp='.true.'
         else
            ln_rstart='.true.'
            ln_tide_ramp='.false.'
         fi
         nn_rstctl=0
         ln_reset_ts='.true.'
      else
         prev_itend=$(./end_time_step $(( year - 1 )) "$rn_rdt" "$year_st")
         rs0=$(printf "%08d" "$prev_itend")
         nn_it000=$(( prev_itend + 1 + offset ))
         ln_rstart='.true.'
         nn_rstctl=2
         ln_tide_ramp='.false.'
         ln_reset_ts='.false.'
      fi

      if [[ "$ln_rstdate" == ".true." ]]; then
         if (( year == year_st )); then
            rs0="$(( year + 1 ))0101"
         else
            rs0="${year}0101"
         fi
      fi

      if (( nn_spin_cycle <= nn_spin )) && [[ "$ln_spin" == ".true." ]]; then
         exp_name="${nam}_S${nn_spin_cycle}"
         rst_prefix="${nam}_S$(( nn_spin_cycle - 1 ))_${rs0}_restart"
      else
         exp_name="${nam}"
         if (( year == year_st )) && [[ "$ln_spin" == ".true." ]]; then
            rst_prefix="${nam}_S$(( nn_spin_cycle - 1 ))_${rs0}_restart"
         else
            rst_prefix="${nam}_${rs0}_restart"
         fi
      fi

      sed \
         -e "s|XXX_EXP_XXX|${exp_name}|g" \
         -e "s|XXX_RS0_XXX|${rst_prefix}|g" \
         -e "s|XXX_TST_XXX|${nn_it000}|g" \
         -e "s|XXX_YEAR_XXX|${year}|g" \
         -e "s|XXX_TEN_XXX|${nn_itend}|g" \
         -e "s|XXX_RDT_XXX|${rn_rdt}|g" \
         -e "s|XXX_RST_XXX|${ln_rstart}|g" \
         -e "s|XXX_RCT_XXX|${nn_rstctl}|g" \
         -e "s|XXX_RSD_XXX|${ln_rstdate}|g" \
         -e "s|XXX_RTS_XXX|${ln_reset_ts}|g" \
         -e "s|XXX_RMP_XXX|${ln_tide_ramp}|g" \
         -e "s|XXX_BTA_XXX|${ln_bt_auto}|g" \
         -e "s|XXX_BTC_XXX|${rn_bt_cmax}|g" \
         -e "s|XXX_RNF_XXX|${sn_rnf}|g" \
         -e "s|XXX_CNF_XXX|${sn_cnf}|g" \
         -e "s|XXX_TID_XXX|${ln_tide}|g" \
         -e "s|XXX_BTD_XXX|${nn_dyn2d_dta}|g" \
         -e "s|XXX_ITF_XXX|${ln_tmx_itf}|g" \
         -e "s|XXX_DHM_XXX|${ln_diaharm}|g" \
         -e "s|XXX_BOO_XXX|${ln_boost}|g" \
         -e "s|XXX_SHA_XXX|${ln_shlat2d}|g" \
         -e "s|XXX_CD0_XXX|${rn_Cd0}|g" \
         -e "s|XXX_GLS_XXX|${ln_gls}|g" \
         -e "s|XXX_TKE_XXX|${ln_tke}|g" \
         -e "s|XXX_EVD_XXX|${ln_zdfevd}|g" \
         -e "s|XXX_BBL_XXX|${ln_trabbl}|g" \
         -e "s|XXX_HOR_XXX|${ln_traldf_hor}|g" \
         -e "s|XXX_ISO_XXX|${ln_traldf_iso}|g" \
         -e "s|XXX_TRI_XXX|${ln_traldf_triads}|g" \
         -e "s|XXX_PRJ_XXX|${ln_hpg_prj}|g" \
         -e "s|XXX_DJC_XXX|${ln_hpg_djc}|g" \
         -e "s|XXX_SCO_XXX|${ln_hpg_sco}|g" \
         -e "s|XXX_LOG_XXX|${ln_loglayer}|g" \
         -e "s|XXX_NLN_XXX|${ln_non_lin}|g" \
         -e "s|XXX_Z0I_XXX|${nn_z0_ice}|g" \
         -e "s|XXX_IMX_XXX|${nn_mxlice}|g" \
         -e "s|XXX_PNI_XXX|${nn_jpni}|g" \
         -e "s|XXX_PNJ_XXX|${nn_jpnj}|g" \
         -e "s|XXX_TDG_XXX|${ln_int_wave_drag}|g" \
         -e "s|XXX_CTD_XXX|${ln_calc_tdiss}|g" \
         -e "s|XXX_FBK_XXX|${ln_crt_fbk}|g" \
         -e "s|XXX_C2D_XXX|${ln_cdmin2d}|g" \
         -e "s|XXX_FRM_XXX|${ln_frm_drg}|g" \
         -e "s|XXX_CST_XXX|${ln_cst_drg}|g" \
         -e "s|XXX_HT0_XXX|${rn_frm_ht0}|g" \
         namelist_cfg_template > "${run_dir}/namelist_cfg"

      sed "s|XXX_RS0_XXX|${rst_prefix}_ice|g" \
         namelist_ice_cfg_template > "${run_dir}/namelist_ice_cfg"

      if grep -q 'XXX_[A-Z0-9_]*_XXX' "${run_dir}/namelist_cfg" "${run_dir}/namelist_ice_cfg"; then
         echo "Error: unsubstituted placeholder(s) remaining in namelists for ${nam}:" >&2
         grep -n 'XXX_[A-Z0-9_]*_XXX' "${run_dir}/namelist_cfg" "${run_dir}/namelist_ice_cfg" >&2
         exit 1
      fi

      if [[ "$IS_ENSEMBLE" == "true" ]]; then
         cp "${run_dir}/namelist_cfg" "${SUBMIT_DIR}/namelist_ENS_${nam}"
      fi
   done

   # ------------------------------------------------------------------
   # 2. Launch NEMO + XIOS for each member
   # ------------------------------------------------------------------
   run_pids=()
   chk_pids=()
   for ens in "${ARRAY[@]}"; do
      nam="${ens%%:*}"
      run_dir=$(get_run_dir "$nam")
      date
      (
         cd "${run_dir}" || exit 1
         run_nemo "$nodes_per_member" "$nnodes_xios" "$nxios"
      ) &
      run_pids+=($!)

      if [[ "$IS_ENSEMBLE" == "false" && -x "${SUBMIT_DIR}/time_step_chk" ]]; then
         "${SUBMIT_DIR}/time_step_chk" "$SLURM_JOB_ID" "$nn_itend" &
         chk_pids+=($!)
      fi
   done

   run_failed=0
   for pid in "${run_pids[@]}"; do
      if ! wait "$pid"; then
         run_failed=1
      fi
   done

   # Stop any still-running timestep watchers once NEMO has finished
   for pid in "${chk_pids[@]}"; do
      kill "$pid" 2>/dev/null || true
      wait "$pid" 2>/dev/null || true
   done
   date

   # ------------------------------------------------------------------
   # 3. Archive outputs & metadata for each member
   # ------------------------------------------------------------------
   if (( year == year_st )) && (( nn_spin_cycle <= nn_spin )) && [[ "$ln_spin" == ".true." ]]; then
      suf="${year}_S${nn_spin_cycle}"
   else
      suf="${year}"
   fi

   for ens in "${ARRAY[@]}"; do
      nam="${ens%%:*}"
      run_dir=$(get_run_dir "$nam")
      cd "${run_dir}" || exit 1

      mkdir -p OUTPUTS meta_out TRANSPORTS

      shopt -s nullglob
      grid_files=( *_??_*grid*.nc )
      ice_files=( *_??_*icemod*.nc )
      shopt -u nullglob

      (( ${#grid_files[@]} > 0 )) && mv "${grid_files[@]}" OUTPUTS/ &
      (( ${#ice_files[@]} > 0 ))  && mv "${ice_files[@]}" OUTPUTS/ &

      for f in ocean.output namelist_cfg namelist_ice_cfg run.stat time.step timing.output; do
         [[ -f "$f" ]] && cp "$f" "meta_out/${f}.${suf}"
      done
      [[ -f run.stat.nc ]] && cp run.stat.nc "meta_out/run.stat.${suf}.nc"

      for f in volume_transport heat_transport salt_transport; do
         [[ -f "$f" ]] && mv "$f" "TRANSPORTS/${f}.${suf}"
      done
   done
   wait
   echo "Moved output"
   date

   # ------------------------------------------------------------------
   # 4. Verify all members reached nn_itend
   # ------------------------------------------------------------------
   if (( run_failed != 0 )); then
      echo "Error: one or more run_nemo invocations exited with a non-zero status." >&2
      exit 1
   fi

   for ens in "${ARRAY[@]}"; do
      nam="${ens%%:*}"
      run_dir=$(get_run_dir "$nam")
      ts_file="${run_dir}/time.step"

      if [[ ! -s "$ts_file" ]]; then
         echo "Error: missing or empty time.step for ${nam} (${ts_file})." >&2
         exit 1
      fi

      current_stp=$(sed -n '1p' "$ts_file" | tr -d '[:space:]')
      echo "${nam}: current_stp=${current_stp}, expected nn_itend=${nn_itend}"

      if ! [[ "$current_stp" =~ ^[0-9]+$ ]] || (( current_stp != nn_itend )); then
         echo "Error: ${nam} stopped at step '${current_stp}' instead of ${nn_itend}." >&2
         exit 1
      fi
   done

   # ------------------------------------------------------------------
   # 5. Optional post-processing (zip/rebuild)
   # ------------------------------------------------------------------
   if [[ "$ln_zip" == ".true." ]]; then
      echo "Zipping"
      for ens in "${ARRAY[@]}"; do
         nam="${ens%%:*}"
         run_dir=$(get_run_dir "$nam")
         cd "${run_dir}" || exit 1
         if [[ "$IS_ENSEMBLE" == "true" ]]; then
            sbatch run_rebuild_zip.slurm "$year"
         else
            sbatch runzip.slurm
         fi
      done
   fi

   # ------------------------------------------------------------------
   # 6. Advance year / spin cycle and check remaining walltime
   # ------------------------------------------------------------------
   if (( nn_spin_cycle > nn_spin )) || [[ "$ln_spin" == ".false." ]]; then
      year=$(( year + 1 ))
   else
      nn_spin_cycle=$(( nn_spin_cycle + 1 ))
   fi

   cd "${SUBMIT_DIR}" || exit 1
   nextyear=$(./check_runtime "$SLURM_JOB_ID" "$YEAR" "$year")
   echo "check_runtime returned: ${nextyear}"

done

# Resubmit if target year_en not yet reached
cd "${SUBMIT_DIR}" || exit 1
if (( year > year_en )); then
   echo "Completed all years up to ${year_en}."
   exit 0
else
   echo "Next segment needed: year=${year}, spin=${nn_spin_cycle}"
   if [[ "$ln_resubmit" == ".true." ]]; then
      echo "Submitting runscript -y ${year} -s ${nn_spin_cycle}"
      sbatch runscript.slurm -y "$year" -s "$nn_spin_cycle"
   fi
fi

exit 0

