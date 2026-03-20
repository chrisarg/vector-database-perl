#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

usage() {
        cat <<'USAGE'
Usage: ./run_same_seed_check.sh [options]

Options:
    --seed <n>              Random seed for database and query generation (default: 265)
    --dim <n>               Vector dimension (default: 256)
    --db-count <n>          Number of database vectors (default: 10000)
    --query-count <n>       Number of query vectors (default: 10)
    --centroids <n>         Number of kmeans centroids (default: 100)
    --nprobe <n>            Number of IVF lists to probe (default: 4)
    --topk <n>              Number of neighbors to report (default: 5)
    --values <n>            Number of vector elements to print (default: 8)
    --help                  Show this help message
USAGE
}

db_file="same_seed_db.msgpack"
query_file="same_seed_query.msgpack"
centroid_file="same_seed_db.kmeans.msgpack"
seed=265
dim=256
db_count=100000
query_count=10
centroids=100
nprobe=4
topk=5
values=8

while [[ $# -gt 0 ]]; do
    case "$1" in
        --seed)
            seed="$2"
            shift 2
            ;;
        --dim)
            dim="$2"
            shift 2
            ;;
        --db-count)
            db_count="$2"
            shift 2
            ;;
        --query-count)
            query_count="$2"
            shift 2
            ;;
        --centroids)
            centroids="$2"
            shift 2
            ;;
        --nprobe)
            nprobe="$2"
            shift 2
            ;;
        --topk)
            topk="$2"
            shift 2
            ;;
        --values)
            values="$2"
            shift 2
            ;;
        --help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown option: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

compare_args=(
    --queries "$query_file"
    --database "$db_file"
    --centroids "$centroid_file"
    --nprobe "$nprobe"
    --topk "$topk"
    --values "$values"
)

./simulate_vectorDB.pl --dim "$dim" --count "$db_count" --seed "$seed" --out "$db_file"
./simulate_vectorDB.pl --dim "$dim" --count "$query_count" --seed "$seed" --out "$query_file"
./kmeans.pl --database "$db_file" --centroids "$centroids"
./compare_ivf_search.pl "${compare_args[@]}"