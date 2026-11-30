''' Catalog timestamps of an appyter derived from the git history of its directory
'''
import os
import subprocess

def _git_log(*args, cwd):
  try:
    return subprocess.run(
      ['git', 'log', *args],
      cwd=cwd, capture_output=True, text=True, check=True,
    ).stdout.splitlines()
  except (OSError, subprocess.CalledProcessError):
    return []

def creation_timestamp(appyter_path):
  ''' The oldest commit containing the appyter's README (following renames)
  '''
  lines = _git_log('--follow', '--pretty=format:%aI', '--', 'README.md', cwd=appyter_path)
  return lines[-1].strip() if lines else None

def update_timestamp(appyter_path):
  ''' The most recent commit touching the appyter's directory
  '''
  lines = _git_log('-n1', '--pretty=format:%aI', '--', '.', cwd=appyter_path)
  return lines[0].strip() if lines else None

def git_timestamps(appyter_path):
  appyter_path = os.path.realpath(appyter_path)
  return dict(
    creation_timestamp=creation_timestamp(appyter_path),
    update_timestamp=update_timestamp(appyter_path),
  )
