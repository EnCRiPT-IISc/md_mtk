# mdrun: pinned MPI runs on a multi-socket Linux machine

`mdrun` starts an Intel MPI program with each rank pinned to its own physical core and
the ranks split evenly over the CPU sockets. It reads the machine's layout from `lscpu`,
so it needs no hard-coded core numbers.

```bash
mdrun <nranks> <program> [arguments...]
```

Why it matters: on the 2 × 14-core Xeon machine, 14 ranks split 7 + 7 over the two
sockets ran the SPC/Fw case in 6.67 s, against 7.7 s with all 14 on one socket
(see `LAMMPS_COMPARISON_NOTES.md`).

## Install

`mdrun` must be a script, not a shell function: `nohup` and `/usr/bin/time` can only
start executables.

Paste this whole block into a terminal. It writes the script to `~/.local/bin/mdrun`.

```bash
mkdir -p ~/.local/bin
cat > ~/.local/bin/mdrun <<'EOF'
#!/bin/bash
# mdrun: run an Intel MPI program with ranks pinned to physical cores,
# spread evenly over the sockets.   usage: mdrun <nranks> <program> [args...]

if [ $# -lt 2 ]; then echo "usage: mdrun <nranks> <program> [args...]" >&2; exit 2; fi
n=$1; shift
case $n in ''|*[!0-9]*|0) echo "mdrun: bad rank count '$n'" >&2; exit 2;; esac

list=$(lscpu -p=CPU,CORE,SOCKET | awk -F, -v n="$n" '
  /^#/ { next }
  !(($2","$3) in seen) {                 # first logical CPU of each physical core
    seen[$2","$3] = 1
    if (!($3 in cnt)) sock[ns++] = $3    # sockets in order of appearance
    cpu[$3, cnt[$3]++] = $1
  }
  END {
    if (ns == 0) { print "mdrun: could not read the CPU topology" > "/dev/stderr"; exit 1 }
    per = int(n / ns); rem = n % ns
    for (i = 0; i < ns; i++) {
      want = per + (i < rem ? 1 : 0)
      if (want > cnt[sock[i]]) {
        total = 0; for (j = 0; j < ns; j++) total += cnt[sock[j]]
        printf "mdrun: %d ranks need %d cores on socket %s, which has %d (%d physical cores in all)\n", \
               n, want, sock[i], cnt[sock[i]], total > "/dev/stderr"
        exit 1
      }
      for (k = 0; k < want; k++) list = list (list == "" ? "" : ",") cpu[sock[i], k]
    }
    print list
  }') || exit 1

echo "mdrun: $n ranks on CPUs $list" >&2
exec env I_MPI_PIN=1 I_MPI_PIN_PROCESSOR_LIST="$list" mpirun -n "$n" "$@"
EOF
chmod +x ~/.local/bin/mdrun
hash -r
```

Then check:

```bash
type mdrun
```

- Expected: `mdrun is /home/<you>/.local/bin/mdrun` (or "mdrun is hashed (...)", which
  means the same).
- If it says "mdrun is a function", an old definition is still in `~/.bashrc`. Remove it
  there, including any `export -f mdrun` line, and open a new terminal.
- If it says "not found", `~/.local/bin` is not on the `PATH`. On Ubuntu it is added at
  the next login once the directory exists; otherwise add
  `export PATH=$HOME/.local/bin:$PATH` to `~/.bashrc`.

Keep only one copy of the script. A second copy elsewhere on the `PATH` (for example
`~/bin/mdrun`) makes it unclear which one runs.

## Use

MD-MTK appends to `sim.log`, so delete it before a fresh run.

```bash
rm -f sim.log
mdrun 14 ./simulate
```

LAMMPS, or any other Intel MPI program:

```bash
mdrun 14 lmp -in in.lmp
```

`mdrun` prints the CPUs it chose before starting, for example:

```
mdrun: 14 ranks on CPUs 0,1,2,3,4,5,6,14,15,16,17,18,19,20
```

### With timing

```bash
time mdrun 14 ./simulate
```

For the detailed report (peak memory and so on):

```bash
/usr/bin/time -v mdrun 14 ./simulate
```

Do not write `mdrun 14 time ./simulate`: there `time` would be handed to `mpirun` as the
program to run.

### In the background with nohup

```bash
rm -f sim.log
nohup mdrun 14 ./simulate > run.log 2>&1 &
```

With timing, either of:

```bash
nohup /usr/bin/time -p mdrun 14 ./simulate > run.log 2>&1 &
nohup bash -c 'time mdrun 14 ./simulate' > run.log 2>&1 &
```

The "ranks on CPUs" line is at the start of `run.log` and the timing lines at the end.

## What it does

- **Physical cores only.** It takes the first logical CPU of each core and ignores the
  hyper-thread siblings, whatever numbering the machine uses.
- **Even split over sockets.** With an odd rank count the extra rank goes to the first
  socket. It works for any number of sockets, including one.
- **No oversubscription.** If the ranks do not fit on physical cores it stops with a
  message and does not fall back to hyper-threads.

On the 2 × 14-core machine (CPUs 0–13 on socket 0, 14–27 on socket 1):

| Ranks | CPUs chosen |
|---|---|
| 2 | 0, 14 |
| 8 | 0–3, 14–17 |
| 14 | 0–6, 14–20 |
| 16 | 0–7, 14–21 |
| 20 | 0–9, 14–23 |
| 28 | 0–27 |
| 29 or more | error: not enough physical cores |

## Checking the pinning

The printed CPU list is what `mdrun` asked for. To see what Intel MPI actually did:

```bash
env I_MPI_DEBUG=4 mdrun 14 ./simulate | grep -i pin
```

The output lists the CPU each rank is bound to.

## Limits

- **Intel MPI only.** Open MPI ignores `I_MPI_PIN_PROCESSOR_LIST`; the equivalent there
  is `mpirun --map-by socket --bind-to core`.
- **One job at a time.** Two `mdrun` jobs started together choose the same cores and
  slow each other down badly. For two concurrent jobs, pin each to its own socket by
  hand:

  ```bash
  env I_MPI_PIN=1 I_MPI_PIN_PROCESSOR_LIST=0-13  mpirun -n 14 ./simulate   # in directory A
  env I_MPI_PIN=1 I_MPI_PIN_PROCESSOR_LIST=14-27 mpirun -n 14 ./simulate   # in directory B
  ```

- **Do not set `I_MPI_PIN_PROCESSOR_LIST` in `~/.bashrc`.** A fixed list is right for one
  rank count only and would apply to every MPI program started from that shell.

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `warning: shell level (1000) too high, resetting to 1` | An old `mdrun` script that ends in `mdrun "$@"` without defining the function, so it starts itself endlessly | `pkill -f bin/mdrun`, then reinstall the script from this file |
| `nohup: failed to run command 'mdrun': No such file or directory` | `mdrun` is a shell function, or the script is not on the `PATH` | Install as a script; check with `type mdrun` |
| `mdrun: N ranks need ... cores on socket ...` | More ranks than physical cores | Use fewer ranks |
| `mdrun: could not read the CPU topology` | `lscpu` is missing or gave no output | Run `lscpu -p=CPU,CORE,SOCKET` by hand to see what it prints |
| Run is much slower than expected | Another pinned job is using the same cores | Check with `top`; see "One job at a time" above |

## Measured on the 2 × 14-core Xeon machine

SPC/Fw water, 6000 atoms, 2000 steps, wall time:

| Ranks | Wall time (s) |
|---|---|
| 14 | 6.9 |
| 16 | 7.1 |
| 20 | 6.5 |
| 28 | 5.8 |

For a single job 28 ranks is fastest. For two jobs at once, 14 ranks each on separate
sockets gives more total throughput (about 7.7 s for both, against 11.6 s for two
consecutive 28-rank runs).

## How it was tested

The core-selection logic was tested against synthetic `lscpu` listings (2 × 14 cores with
hyper-threads, and a layout where CPU numbers alternate between sockets). Confirm the
printed CPU list on any new machine before relying on it.
