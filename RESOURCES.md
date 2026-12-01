# Resources

What the work cost. Wall times are from Slurm accounting (`sacct`). The token count was not recorded.

## Compute

| Job | What | Hardware | Wall time (Slurm) |
|---|---|---|---|
| 2179290, 2179292, 2179607 | builds | 16 CPU cores | 3 + 5 + 5 min |
| 2179296 | engine tests, first round | 1 L40S | 17 min |
| 2179608 | engine tests, final round | 1 L40S | 28 min |
| 2179609 | E4 exchange, segment 1 | 1 L40S | 30 min |
| 2179610 | E4 no exchange, 8 × 500 ps | 1 L40S | 58 min |
| 2179299 | unbiased run for g(r), 869 ps | 1 L40S | 10 min |
| 2179611, 2179778 | 8-replica runs without wrapping | 1 L40S | 11 + 9 min |
| 2179857 | static shift test and first A/B/C runs | 1 L40S | 15 min |
| 2179298, 2179602, 2179779 | short checks | 1 L40S | 2 min in total |
| 2180917 | single-replica bug runs, 3 × up to 1 ns | 1 L40S | 27 min |
| 2180918 | E4 exchange, segment 2 | 1 L40S | 30 min |
| – | unit tests and all analysis | laptop | seconds |

About 4 GPU-hours and 0.2 hours on 16 CPU cores in total.

Throughput for orientation: eight replicas of the 648-atom test system share one L40S at about 13 ns/day each.

## AI agent

| Item | Value |
|---|---|
| Model | Claude Fable 5.2 (`claude-fable-5-2`) in Claude Code |
| Sessions | 1 (2026-12-01, about 04:00 to the time of writing) |
| Tokens | not recorded |
| Human time | direction and review by J. Pfaendtner |
