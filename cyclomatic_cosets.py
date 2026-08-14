#
#
n = 8191
unvisited = set(range(n))
cosets = []

while unvisited:
  s = min(unvisited)
  coset = set()
  curr = s
  while True:
    coset.add(curr)
    curr = (2 * curr) % n
    if curr == s:
      break
  unvisited -= coset
  cosets.append(sorted(list(coset)))

print(f"Total number of cyclotomic classes: {len(cosets)}")

print(cosets)


from collections import defaultdict

n = 8191
unvisited = set(range(n))
cosets_by_size = defaultdict(list)

while unvisited:
    s = min(unvisited)
    coset = set()
    curr = s
    while True:
        coset.add(curr)
        curr = (2 * curr) % n
        if curr == s:
            break
    unvisited -= coset

    sorted_coset = sorted(list(coset))
    cosets_by_size[len(sorted_coset)].append(sorted_coset)

# Print all results grouped by size
total_classes = sum(len(v) for v in cosets_by_size.values())
print(f"Total number of cyclotomic classes: {total_classes}\n")

for size in sorted(cosets_by_size.keys()):
    classes = cosets_by_size[size]
    print(f"=== Size {size} Classes ({len(classes)} total) ===")
    for c in classes:
        print(f"  Leader {c[0]}: {c}")
    print()

filename = "cyclotomic_classes_13.txt"

with open(filename, "w") as f:
    total_classes = sum(len(v) for v in cosets_by_size.values())
    f.write(f"Total number of cyclotomic classes: {total_classes}\n\n")

    for size in sorted(cosets_by_size.keys()):
        classes = cosets_by_size[size]
        f.write(f"=== Size {size} Classes ({len(classes)} total) ===\n")
        for c in classes:
            f.write(f"  Leader {c[0]}: {c}\n")
        f.write("\n")

print(f"Successfully wrote all {total_classes} classes to '{filename}'.")