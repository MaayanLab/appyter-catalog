import re
import sys

name = '{{ cookiecutter.name }}'
if not re.match(r'^[a-zA-Z][a-zA-Z0-9_-]*$', name):
  print(f"name {name!r} should start with a letter and only contain letters, digits, _ and - (it's used in the url)")
  sys.exit(1)

r_version = '{{ cookiecutter.r_version }}'
if r_version != 'none' and not re.match(r'^[0-9]+\.[0-9]+(\.[0-9]+)?$', r_version):
  print(f"r_version {r_version!r} should be `none` or an R version, e.g. 4.6")
  sys.exit(1)
