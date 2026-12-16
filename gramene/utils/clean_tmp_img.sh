#!/bin/bash
# Daily cleanup of generated images; run from root's crontab, e.g.:
#   30 3 * * * /usr/local/ensembl-live/gramene-live/gramene/utils/clean_tmp_img.sh
# Page images are only needed for the few seconds it takes a browser to load them,
# but the site writes several GB a day (more under crawler load), so keep 1 day only.
# Removes image files older than KEEP_DAYS days (default 1), then any dated subfolders left empty.
set -eu
IMGDIR=${IMGDIR:-/usr/local/ensembl-live/tmp/img/tmp/temporary}
KEEP_DAYS=${KEEP_DAYS:-1}
[ -d "$IMGDIR" ] || exit 0

find "$IMGDIR" -type f -mtime +"$KEEP_DAYS" -delete
find "$IMGDIR" -mindepth 1 -type d -empty -delete
