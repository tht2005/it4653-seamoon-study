#!/bin/sh
# Pack the frames that anim_motion.R drew into anim_<protein>.gif and anim_<protein>.mp4. Run from tex/:
#   sh pack_anim.sh 5SUPA_7LUVM
# The GIF is at most 480 pixels wide, with one palette of its own colours for all frames and no dithering, so that the colours stay clean and
# the file stays under about 3 MB. The MP4 keeps the full size of the frames. Both hold one loop of 48 frames, 14 a second.
set -e
p="$1"
fps=14
ffmpeg -v error -y -threads 1 -filter_threads 1 -framerate $fps -i "frames/$p/f%03d.png" -filter_complex_threads 1 -filter_complex \
  "[0:v]scale='min(480,iw)':-2:flags=lanczos,split[a][b];[a]palettegen=max_colors=48:stats_mode=full[pal];[b][pal]paletteuse=dither=none:diff_mode=rectangle" \
  -loop 0 "anim_$p.gif"
ffmpeg -v error -y -framerate $fps -i "frames/$p/f%03d.png" \
  -c:v libx264 -preset slow -crf 20 -pix_fmt yuv420p -movflags +faststart -threads 1 "anim_$p.mp4"
ls -l "anim_$p.gif" "anim_$p.mp4"
