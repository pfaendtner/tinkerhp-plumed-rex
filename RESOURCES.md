# Resources

What the work cost. Figures marked **pending** need the cluster accounting (`sacct`) or the session usage record and
were not available when this file was written.

## Compute

| Item | Hardware | Wall time |
|---|---|---|
| Builds (3 jobs; incremental rebuild about 5 min each) | 16 CPU cores | **pending** |
| Engine tests, final round (job 2179608) | 1 L40S, 8 MPI tasks | about 25 min |
| Engine tests, first round (job 2179296) | 1 L40S | **pending** |
| E4 sampling runs (3 jobs) | 1 L40S each | **pending** |
| Upstream-bug runs (jobs 2179778, 2179857, 2179611) | 1 L40S each | **pending** |
| Unit tests and all analysis | laptop | seconds |

Throughput for orientation: eight replicas of the 648-atom test system share one L40S at about 13 ns/day each.

## AI agent

| Item | Value |
|---|---|
| Model | Claude Fable 5.2 (`claude-fable-5-2`) in Claude Code |
| Sessions | 1 (2026-12-01, about 04:00 to the time of writing) |
| Tokens | **pending** |
| Human time | direction and review by J. Pfaendtner |
