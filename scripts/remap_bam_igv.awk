BEGIN { OFS="\t" }

function trim_prefix(x, pre,   y) {
  y = x;
  if (index(x, pre) == 1) {
    y = substr(x, length(pre) + 1);
  }
  return y;
}

function mapchr(s,   y) {
  y = trim_prefix(s, prefix);
  if (style == "ucsc") {
    if (y == "MT") return "chrM";
    return "chr" y;
  }
  return y;
}

# Header SQ lines: rewrite SN: tokens
/^@SQ/ {
  for (i = 1; i <= NF; i++) {
    if ($i ~ /^SN:/) {
      split($i, a, ":");
      $i = "SN:" mapchr(a[2]);
    }
  }
  print; next;
}

# Other headers unchanged
/^@/ { print; next }

# Alignments: columns 3 (RNAME) and 7 (RNEXT)
{
  if ($3 != "*") $3 = mapchr($3);
  if ($7 != "=" && $7 != "*") $7 = mapchr($7);
  print;
}

