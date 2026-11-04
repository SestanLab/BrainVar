# Portable YAML subset parser for config.yaml (no PyYAML required).
# Usage: awk -f parse_yaml.awk -v key="slurm.partition" config.yaml
BEGIN {
  if (key == "") {
    print "parse_yaml.awk: key variable required" > "/dev/stderr"
    exit 2
  }
  n_target = split(key, target_parts, ".")
}

function trim(s) {
  sub(/^[ \t\r\n]+/, "", s)
  sub(/[ \t\r\n]+$/, "", s)
  return s
}

function strip_comment(s) {
  sub(/[ \t]+#.*$/, "", s)
  return s
}

function unquote(s,    n) {
  s = trim(s)
  n = length(s)
  if (n >= 2 && substr(s, 1, 1) == "\"" && substr(s, n, 1) == "\"") {
    return substr(s, 2, n - 2)
  }
  return s
}

function indent_of(s,    i, c) {
  for (i = 1; i <= length(s); i++) {
    c = substr(s, i, 1)
    if (c != " " && c != "\t") {
      return i - 1
    }
  }
  return length(s)
}

function rebuild_path(    i, p) {
  p = stack[0]
  for (i = 1; i <= depth; i++) {
    p = p "." stack[i]
  }
  return p
}

function emit_value(v) {
  v = unquote(strip_comment(v))
  if (v == "true" || v == "false") {
    print v
  } else {
    print v
  }
  found = 1
  exit 0
}

/^[ \t]*#/ { next }
/^[ \t]*$/ { next }

{
  line = $0
  ind = indent_of(line)
  sub(/^[ \t]+/, "", line)

  if (line !~ /:/) {
    next
  }

  split(line, parts, ":")
  k = trim(parts[1])
  v = trim(substr(line, index(line, ":") + 1))

  depth = ind / 2
  stack[depth] = k
  for (i = depth + 1; i <= 20; i++) {
    delete stack[i]
  }

  path = rebuild_path()

  if (path == key) {
    emit_value(v)
  }
}

END {
  if (!found) {
    exit 1
  }
}
