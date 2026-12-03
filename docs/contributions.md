# Appyter Catalog Contribution Guide

## Who should contribute?
Anyone who wants to! Please create a pull request to add new content.

## Quick Start
1. Install [uv](https://docs.astral.sh/uv/) (or `pip install` the appyter cli below and drop the `uvx --from ...`).
2. Create an initial appyter in the `appyters` directory using `appyter init` (optionally from an existing notebook: `appyter init my_notebook.ipynb`)
  ```bash
  cd appyters
  uvx --from 'appyter[appyter_init] @ git+https://github.com/MaayanLab/appyter@08636b647137c16f224d444b1ab70bf7a9dd9ec5' appyter init
  # repond to prompts
  ```
3. Review and update all generated files in the directory.
  - `*.ipynb`: The jupyter notebook is the source code of your appyter, for more information about developing appyters, refer to the appyter docs: <https://github.com/maayanLab/appyter/>. It might also be helpful to review other appyters on the catalog.
  - `README.md`: is used on the appyter landing page of the catalog, rather than setup instructions it should have a longer, more elaborate, description of your appyter for potential users of it.
  - `appyter.json`: has basic metadata about your appyter used for filtering and searching it in the catalog. You should update it with pertinent tags (preferrably, overlapping tags to those seen on the current catalog), and you should also add an image.
    - image: An image for your appyter should be located in a directory `static` under your appyter directory, it should be `png` and precisely `1280x720px`. The filename should be used for the `appyter.json` `image` key.
  - `requirements.txt`: has the python packages one needs to install to use all features of the appyter, including `appyter[production]`, pinned like the other appyters in the catalog (e.g. [appyters/example/requirements.txt](../appyters/example/requirements.txt))
  - `Dockerfile`: builds a standalone image of your appyter, the catalog adds its integration on top of it. `requirements.txt` is installed together with the appyter library so that all dependencies are resolved with it, the exact appyter library version is then installed last from the `ARG APPYTER_VERSION=...` line near the end (see [appyters/example/Dockerfile](../appyters/example/Dockerfile)): updating the appyter library only means changing that line, which only rebuilds the image from there. Additional system packages go in the `apt-get install` list, and any other slow steps above the appyter library version. If your appyter uses R, add a `setup.R` installing its R packages and regenerate the Dockerfile so it includes R with `appyter dockerize -o Dockerfile` from your appyter's directory (the same goes for system packages listed in a `deps.txt`).
4. Validate your appyter. Note that this is run when you make a Pull Request as well.
  ```bash
  # install dependencies to run the tests
  pip install -r compose/requirements.txt -r validate/requirements.txt
  # run the tests on your changes to the repo
  python validate/validate_merge.py -vvv
  ```
5. If all goes well, submit a pull request and it should validate there too, be merged, and deployed in production for the wider community of users to access! Thank you!

## Example
An example appyter exists featuring a complete appyter using most appyter features for your reference, it's under [appyters/example/](../appyters/example).
