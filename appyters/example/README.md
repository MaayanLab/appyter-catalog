# Example

This is an example appyter in the catalog. Please reference it when submitting your own appyter.

- `{name}/{name}.ipynb`: The appyter iteself
- `{name}/README.md`: Long description of appyter
- `{name}/Dockerfile`: Docker image for your appyter (system packages go in its `apt-get install` list), see [docs/contributions.md](../../docs/contributions.md)
- `{name}/requirements.txt`: Python dependencies necessary to run your appyter
- `{name}/appyter.json`: Metadata about your appyter to be used for the website, be sure to make `"public": true` if you want it visible in the catalog.

![Screenshot](./static/screenshot.png)
