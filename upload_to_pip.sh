#!/bin/sh
set -eu

uv build --clear
# Twine 7 is the first release that supports uploading Core Metadata 2.5.
uvx --from 'twine>=7.0.0' twine upload --repository pypi dist/* --verbose
