"""python make_finer_table.py halves.tab OUTPUT: King's table of December 30 with twelve finer chances, cut in halves.

halves.tab has 4,096 entries in units of 1/5000. The output has 8,192 entries in units of 1/100000.
Two parts with the same half number get 1 or 0. With different numbers they get 2r - 1 or 2r, so the average stays r."""
import sys
UNIT = 100000
FINER = {(0, 222): 4431, (0, 4653): 93065, (0, 4816): 96317, (1, 4877): 97534, (4, 4989): 99772, (6, 4943): 98853,
         (7, 4840): 96797, (8, 4709): 94181, (9, 4992): 99839, (10, 4863): 97259, (11, 4966): 99319, (12, 4653): 93056}  # (z, King's chance): ours
words = open(sys.argv[1]).read().split()
if words[:3] != ["8", "5000", "12"]: sys.exit("this is not halves.tab")
table, used = [], set()
for i, x in enumerate(map(int, words[15:15 + 4096])):
    key = (i // 64, x)
    if 0 < x < 5000: used.add(key); table.append(FINER[key])
    else: table.append(x * UNIT // 5000)
if used != set(FINER): sys.exit("a chance is missing in the table")
same = [UNIT if 2 * x > UNIT else 0 for x in table]
different = [2 * x - UNIT if 2 * x > UNIT else 2 * x for x in table]
with open(sys.argv[2], "w", newline="\n") as f:
    f.write(f"8 {UNIT} 13" + " 2" * 13 + "\n" + " ".join(map(str, same + different)) + "\n0\n")
print(f"{sum(0 < x < UNIT for x in table)} random entries of 4096 became {sum(0 < x < UNIT for x in different)} of 8192")
