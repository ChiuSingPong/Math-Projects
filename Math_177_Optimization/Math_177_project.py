# MATH 177 — Logical design (Williams 12.12)
# 0–1 MILP that finds the minimum-NOR circuit for XOR in the fixed 7-gate tree

import pulp as pl

#
I = range(1, 8)
children = {1: (2, 3), 2: (4, 5), 3: (6, 7)}  # internal gates
leaves = [4, 5, 6, 7]
rows = {1: (0, 0), 2: (0, 1), 3: (1, 0), 4: (1, 1)}

# Model
m = pl.LpProblem("MinNOR_XOR", pl.LpMinimize)

# Variables
s  = pl.LpVariable.dicts("s",  I, 0, 1, pl.LpBinary)  # gate exists
t1 = pl.LpVariable.dicts("t1", I, 0, 1, pl.LpBinary)  # A into gate i
t2 = pl.LpVariable.dicts("t2", I, 0, 1, pl.LpBinary)  # B into gate i
x  = pl.LpVariable.dicts("x",  [(i,l) for i in I for l in rows], 0, 1, pl.LpBinary)  # output of gate i on row l

# Objective: minimize number of gates used
m += pl.lpSum(s[i] for i in I)

# External inputs only if gate exists
for i in I:
    m += s[i] - t1[i] >= 0
    m += s[i] - t2[i] >= 0

# Fan-in limit for internal gates (two inputs total: children counted only if present)
for i in children:
    j, k = children[i]
    m += s[j] + s[k] + t1[i] + t2[i] <= 2

# NOR logic per truth-table row
for l, (A, B) in rows.items():
    # External inputs cannot be 1 together with NOR output = 1
    for i in I:
        m += A * t1[i] + x[(i, l)] <= 1
        m += B * t2[i] + x[(i, l)] <= 1
    # Internal gate cannot be 1 with any child = 1
    for i in children:
        j, k = children[i]
        m += x[(j, l)] + x[(i, l)] <= 1
        m += x[(k, l)] + x[(i, l)] <= 1
    # If gate is present and any input is used it participates consistently
    for i in leaves:
        m += A * t1[i] + B * t2[i] + x[(i, l)] - s[i] >= 0
    for i in children:
        j, k = children[i]
        m += A * t1[i] + B * t2[i] + x[(j, l)] + x[(k, l)] + x[(i, l)] - s[i] >= 0

# No phantom 1s
for i in I:
    for l in rows:
        m += s[i] - x[(i, l)] >= 0

# Enforce XOR on gate 1
m += x[(1, 1)] == 0
m += x[(1, 2)] == 1
m += x[(1, 3)] == 1
m += x[(1, 4)] == 0

# Gate 1 must exist
m += s[1] >= 1

# Solve
m.solve(pl.PULP_CBC_CMD(msg=False))

# Print results
print("Status:", pl.LpStatus[m.status])
print("Minimum gates:", sum(int(pl.value(s[i])) for i in I))
print("s_i (used):", {i: int(pl.value(s[i])) for i in I})
print("t_i1,t_i2 (A,B connected):", {i: (int(pl.value(t1[i])), int(pl.value(t2[i]))) for i in I})
print("x_il outputs:", {(i, l): int(pl.value(x[(i, l)])) for i in I for l in rows})

# Pretty verification table
order = [(0,0), (0,1), (1,0), (1,1)]
header = ["Gate", "x(0,0)", "x(0,1)", "x(1,0)", "x(1,1)"]
print("\nVerification table:")
print("{:>4} {:>6} {:>7} {:>7} {:>7}".format(*header))
for i in I:
    rowvals = [pl.value(x[(i, l)]) for l in rows]
    print("{:>4} {:>6.0f} {:>7.0f} {:>7.0f} {:>7.0f}".format(
        i, rowvals[0], rowvals[1], rowvals[2], rowvals[3]
    ))
