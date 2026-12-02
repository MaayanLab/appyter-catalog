import os

if '{{ cookiecutter.r_version }}' == 'none':
  os.remove('setup.R')
