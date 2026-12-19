# Provenance records of builds and Condor jobs; sourced by build_parmoon.sh and the run scripts.
#
#   write_build_info <repo> <targets...>
#       writes parmoon_build_info.txt in the build folder (the current folder): the commit the
#       programs were built from, whether the working tree had local changes (and a hash of
#       them), host, date, cmake configuration, one line per program with its md5 sum.
#   write_job_meta <file> <repo> <exe> <input or ""> <arguments...>
#       writes the start of a job record (meta.txt): name, host, CPU, Condor job id, submit
#       file (JOB_SUBMIT, set in the submit file), the commit of <repo> at run time, the build
#       record and md5 sum of <exe>, the md5 sum of the input file, the arguments, the start time.
#   finish_job_meta <file> <wall seconds> <exit status>
#       appends end time, wall time and exit status.
# The commit at run time and the build commit can differ (repository updated after the build);
# the build commit is the one that produced the results.

_git() { (cd "$1" 2>/dev/null && shift && git "$@" 2>/dev/null); }

_repo_state() {  # repo -> "commit <hash> branch <b> clean|modified <n> files (diff md5 <h>)"
  local r=$1 h b n d
  h=$(_git "$r" rev-parse HEAD); b=$(_git "$r" rev-parse --abbrev-ref HEAD)
  n=$(_git "$r" status --porcelain --untracked-files=no | wc -l)
  if [ "${n:-0}" -eq 0 ]; then
    echo "${h:-unknown} branch ${b:-unknown} clean"
  else
    d=$(_git "$r" diff HEAD | md5sum | cut -c1-12)
    echo "${h:-unknown} branch ${b:-unknown} modified $n files (diff md5 $d)"
  fi
}

_md5() { [ -f "$1" ] && md5sum "$1" | cut -d' ' -f1 || echo "missing"; }

write_build_info() {
  local r=$1; shift
  {
    echo "commit $(_repo_state "$r")"
    echo "subject $(_git "$r" log -1 --format=%s)"
    echo "host $(hostname)"
    echo "date $(date -Iseconds)"
    [ -f CMakeCache.txt ] && echo "cmake_build_type $(sed -n 's/^CMAKE_BUILD_TYPE:[A-Z]*=//p' CMakeCache.txt)"
    [ -f CMakeCache.txt ] && echo "petsc $(sed -n 's/^PETSC_DIR:[A-Z]*=//p' CMakeCache.txt) $(sed -n 's/^PETSC_ARCH:[A-Z]*=//p' CMakeCache.txt)"
    local t exe
    for t in "$@"; do
      exe=./parMooN_${t}_SEQUENTIAL
      echo "program $exe md5 $(_md5 "$exe")"
    done
  } > parmoon_build_info.txt
  echo "build record: $(pwd)/parmoon_build_info.txt"
}

write_job_meta() {
  local f=$1 r=$2 exe=$3 input=$4; shift 4
  local dir bi
  dir=$(cd "$(dirname "$exe")" 2>/dev/null && pwd)
  bi=$dir/parmoon_build_info.txt
  {
    echo "name $(basename "$(dirname "$f")")"
    echo "host $(hostname)"
    echo "cpu $(grep -m1 'model name' /proc/cpuinfo 2>/dev/null | sed 's/.*: //')"
    if [ -n "${_CONDOR_JOB_AD:-}" ] && [ -f "$_CONDOR_JOB_AD" ]; then
      echo "condor_job $(sed -n 's/^ClusterId = //p' "$_CONDOR_JOB_AD").$(sed -n 's/^ProcId = //p' "$_CONDOR_JOB_AD")"
    fi
    echo "submit_file ${JOB_SUBMIT:-unknown}"
    echo "repo_at_run $(_repo_state "$r")"
    echo "program $exe md5 $(_md5 "$exe")"
    if [ -f "$bi" ]; then
      echo "build_commit $(sed -n 's/^commit //p' "$bi")"
      echo "build_date $(sed -n 's/^date //p' "$bi")"
      grep -q "md5 $(_md5 "$exe")" "$bi" || echo "build_warning program md5 differs from $bi (rebuilt by hand?)"
    else
      echo "build_commit unknown (no parmoon_build_info.txt next to the program; build with build.sub)"
    fi
    [ -n "$input" ] && echo "input $input md5 $(_md5 "$input")"
    echo "arguments $*"
    echo "start $(date -Iseconds)"
  } > "$f"
}

finish_job_meta() {
  { echo "end $(date -Iseconds)"; echo "wall $2"; echo "status $3"; } >> "$1"
}
