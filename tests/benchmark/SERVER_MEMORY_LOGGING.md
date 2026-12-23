# Logging scStudio container memory during the benchmark

We are measuring how much time and memory each scStudio analysis step uses on the public
server (reviewer request). The steps are run from a browser. The browser can see the time but
not the memory, so we need a memory log from the host while the runs happen.

Everything below only reads information; nothing is changed on the server.

## 1. Before the run: server details (run once, send us the output)

```bash
{
  echo "## host"; hostname; uname -a; nproc; free -g; lscpu | grep -E 'Model name|^CPU\(s\)|Thread|Socket'
  echo "## docker"; docker version --format '{{.Server.Version}}'; docker info --format 'CPUs={{.NCPU}} Mem={{.MemTotal}}'
  echo "## scStudio images"; docker images --format '{{.Repository}}:{{.Tag}} {{.ID}} {{.CreatedAt}}' | grep -i scstudio
} > scstudio_server_info.txt 2>&1
```

Please also send the ShinyProxy settings for the scStudio apps (`application.yml`): the
`container-memory-limit`, `container-memory-request`, `container-cpu-limit` and any
`container-volumes` lines. The volumes show whether saved sessions (the `tokens/` folder)
survive container restarts.

## 2. During the run: log memory every 2 seconds

Start this before we begin and stop it with Ctrl+C when we tell you we are done:

```bash
echo "time,container,image,cpu,mem_usage,mem_percent" > scstudio_mem.csv
while true; do
  now=$(date +%Y-%m-%dT%H:%M:%S)
  docker stats --no-stream --format '{{.ID}},{{.Name}},{{.CPUPerc}},{{.MemUsage}},{{.MemPerc}}' |
  while IFS=, read -r id name cpu mem memp; do
    img=$(docker inspect --format '{{.Config.Image}}' "$id" 2>/dev/null)
    case "$img" in *scstudio*) echo "$now,$name,$img,$cpu,\"$mem\",$memp";; esac
  done >> scstudio_mem.csv
  sleep 2
done
```

The log only includes scStudio containers. Please send us `scstudio_mem.csv` and
`scstudio_server_info.txt`.

## 3. Package versions in the images the server runs (for the versioned environment)

Run in the same folder as `application.yml` (see the live copy step in the instructions):

```bash
for img in $(grep -o 'martabica/scstudio-[a-z]*:[0-9.]*' application.yml | sort -u); do
  echo "## $img"
  docker image inspect --format 'id={{.Id}} digest={{.RepoDigests}} created={{.Created}}' "$img"
  docker run --rm --entrypoint R "$img" -q -s -e 'sessionInfo(); ip <- installed.packages()[, c("Package","Version")]; write.csv(ip, stdout(), row.names = FALSE)'
done > scstudio_image_versions.txt 2>&1
```
