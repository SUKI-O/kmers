# function 

myseff() {
    if [ -z "$1" ]; then echo "Usage: myseff <JOB_ID>"; return 1; fi
    sacct -j "$1" -n -P --format=JobID,State,AllocCPUS,ReqMem,MaxRSS,ElapsedRaw,TotalCPU | awk -F'|' '
    function to_sec(t) {
        d=0; if (index(t,"-")) { split(t,a,"-"); d=a[1]; t=a[2] }
        split(t,b,":"); return d*86400 + b[1]*3600 + b[2]*60 + b[3]
    }
    function to_gb(m) {
        if (m=="") return 0; v=m+0
        if (m ~ /K/) return v/1048576
        if (m ~ /M/) return v/1024
        if (m ~ /G/) return v
        if (m ~ /T/) return v*1024
        return v/1073741824
    }
    $1 ~ /^[0-9]+$/ { state=$2; cpus=$3; req_mem=to_gb($4); elapsed=$6; cpu_sec=to_sec($7) }
    $5 != "" { rss=to_gb($5); if (rss > max_rss) max_rss=rss }
    END {
        core_wall = elapsed * cpus
        cpu_eff = (core_wall > 0) ? (cpu_sec / core_wall) * 100 : 0
        mem_eff = (req_mem > 0) ? (max_rss / req_mem) * 100 : 0
        printf "State             : %s\n", state
        printf "Cores Allocated   : %d\n", cpus
        printf "Wall-Clock Time   : %d sec (%.2f min)\n", elapsed, elapsed/60
        printf "CPU Efficiency    : %.2f%% (%.1f / %.1f core-sec)\n", cpu_eff, cpu_sec, core_wall
        printf "Memory Utilized   : %.2f GB of %.2f GB requested (%.2f%%)\n", max_rss, req_mem, mem_eff
    }'
}


sacct -j 7435998 -n -P --format=JobID,State,AllocCPUS,ReqMem,MaxRSS,ElapsedRaw,TotalCPU | awk -F'|' '
function to_sec(t) {
    d=0; if (index(t,"-")) { split(t,a,"-"); d=a[1]; t=a[2] }
    split(t,b,":"); return d*86400 + b[1]*3600 + b[2]*60 + b[3]
}
function to_gb(m) {
    if (m=="") return 0; v=m+0
    if (m ~ /K/) return v/1048576
    if (m ~ /M/) return v/1024
    if (m ~ /G/) return v
    if (m ~ /T/) return v*1024
    return v/1073741824
}
$1 ~ /^[0-9]+$/ { state=$2; cpus=$3; req_mem=to_gb($4); elapsed=$6; cpu_sec=to_sec($7) }
$5 != "" { rss=to_gb($5); if (rss > max_rss) max_rss=rss }
END {
    core_wall = elapsed * cpus
    cpu_eff = (core_wall > 0) ? (cpu_sec / core_wall) * 100 : 0
    mem_eff = (req_mem > 0) ? (max_rss / req_mem) * 100 : 0
    printf "State             : %s\n", state
    printf "Cores Allocated   : %d\n", cpus
    printf "Wall-Clock Time   : %d sec (%.2f min)\n", elapsed, elapsed/60
    printf "CPU Efficiency    : %.2f%% (%.1f / %.1f core-sec)\n", cpu_eff, cpu_sec, core_wall
    printf "Memory Utilized   : %.2f GB of %.2f GB requested (%.2f%%)\n", max_rss, req_mem, mem_eff
}'
