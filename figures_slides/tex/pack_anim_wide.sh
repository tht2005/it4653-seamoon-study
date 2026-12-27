#!/bin/sh
# Pack the frames that anim_motion_wide.R drew into anim_<protein>_wide.gif and anim_<protein>_wide.mp4, and keep the
# first frame, the largest swing, as still_<protein>.png for a PDF slide. Run from tex/:
#   sh pack_anim_wide.sh 5SUPA_7LUVM
# The GIF is at most 960 pixels wide, with one palette of its own colours for all frames and no dithering. The MP4 keeps
# the full size of the frames. Both hold one loop of 48 frames, 14 a second.
set -e
p="$1"
fps=14
ffmpeg -v error -y -threads 1 -filter_threads 1 -framerate $fps -i "frames/$p/f%03d.png" -filter_complex_threads 1 -filter_complex \
  "[0:v]scale='min(960,iw)':-2:flags=lanczos,split[a][b];[a]palettegen=max_colors=48:stats_mode=full[pal];[b][pal]paletteuse=dither=none:diff_mode=rectangle" \
  -loop 0 "anim_${p}_wide.gif"
ffmpeg -v error -y -threads 1 -framerate $fps -i "frames/$p/f%03d.png" \
  -c:v libx264 -preset slow -crf 20 -pix_fmt yuv420p -movflags +faststart -threads 1 "anim_${p}_wide.mp4"
cp "frames/$p/f001.png" "still_$p.png"
ls -l "anim_${p}_wide.gif" "anim_${p}_wide.mp4" "still_$p.png"
