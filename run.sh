#!/bin/bash
# run.sh - calculates the explosion on a graphics card and makes a film of it.
#   bash run.sh preview   small and quick, to see what a change does
#   bash run.sh final     in full: 4K on a card with 96 GB, 1080p on one with 24 GB
#   bash run.sh check     only looks whether this computer can do it
#   bash run.sh status    how far it is
# It works on by itself if the connection breaks. Start it again to watch it, or to go on where it stopped. What you can change is in settings.txt.
cd "$(dirname "$0")" || exit 1
HERE=$PWD FRAMES=178

say() { echo "$(date +%H:%M:%S)  $*"; }
fail() { say "STOPPED: $*"; exit 1; }
clock() { if [ "$1" -lt 90 ]; then echo "$1 seconds"; else echo "$((($1 + 30) / 60)) minutes"; fi; }

check() {  # sets CARD, GB, NVCC
  [ "$(uname -s)" = Linux ] || fail "this needs Linux with an Nvidia card (on Windows: WSL2). Rent one, or use another computer."
  command -v nvidia-smi > /dev/null || fail "there is no Nvidia card here, or its driver is missing (nvidia-smi was not found)."
  local line; line=$(nvidia-smi --query-gpu=name,memory.total,memory.used --format=csv,noheader,nounits 2> /dev/null | head -1)
  CARD=${line%%,*}; local mem=${line#*, } used; used=${mem#*, } mem=${mem%%,*}
  [[ $mem =~ ^[0-9]+$ ]] || fail "the Nvidia driver does not answer (try: nvidia-smi). On a rented card: terminate it and take another one."
  [[ $used =~ ^[0-9]+$ ]] || used=0
  GB=$(((mem + 512) / 1024))
  say "card: $CARD, $GB GB of memory"
  [ "$GB" -ge 15 ] || fail "$GB GB are too little. The preview needs 16 GB, the full film 24 GB, and in 4K 96 GB."
  [ $((mem - used)) -ge 14500 ] || fail "another program is using $((used / 1024)) GB of the card. Close it first."
  NVCC=$(ls -d /usr/local/cuda/bin/nvcc /usr/local/cuda-*/bin/nvcc 2> /dev/null | sort -V | tail -1); NVCC=${NVCC:-$(command -v nvcc)}
  [ -n "$NVCC" ] || fail "the CUDA compiler (nvcc) is missing. On Runpod, take the official PyTorch template, which has it. On your own computer, install Nvidia's CUDA Toolkit, 12.8 or newer (developer.nvidia.com/cuda-downloads)."
  say "CUDA: $("$NVCC" --version | grep -o 'release [0-9.]*')"
  local need=""
  command -v ffmpeg > /dev/null || need="$need ffmpeg"
  command -v g++ > /dev/null || need="$need g++"
  command -v python3 > /dev/null || need="$need python3"
  [ -e /usr/include/zlib.h ] || need="$need zlib1g-dev"
  if [ -n "$need" ]; then
    [ "$(id -u)" = 0 ] && command -v apt-get > /dev/null || fail "missing:$need. Install with: sudo apt install$need"
    say "installing:$need"
    (apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends $need) > out/install.txt 2>&1 || fail "could not install$need, see out/install.txt"
  fi
  local room; room=$(($(df -Pk . | tail -1 | awk '{print $4}') / 1048576))
  [ "$room" -ge "$1" ] || fail "only $room GB free on this disk, $1 GB are needed."
  say "disk: $([ "$room" -gt 5000 ] && echo "shared, so its free space cannot be seen; the volume of a Pod should have 40 GB" || echo "$room GB free")"
}

build() {
  mkdir -p build
  local now; now=$( (cat code/*; "$NVCC" --version; uname -m) | cksum)
  [ "$(cat build/made_from 2> /dev/null)" = "$now" ] && return
  say "building the programs, about a minute"
  local flags="-O3 -std=c++17 --use_fast_math -arch=compute_75 -diag-suppress 68,177,550,20012,20014,20050" lib; lib=$(cd "$(dirname "$(readlink -f "$NVCC")")/.." && pwd)
  "$NVCC" $flags code/print.cu -o build/print -lcufft -lz -Xlinker "-rpath=$lib/lib64" > build/print.txt 2>&1 &
  "$NVCC" $flags code/film.cu -o build/film -lz > build/film.txt 2>&1 || { wait; grep -m3 -i error build/film.txt; fail "code/film.cu could not be built, see build/film.txt"; }
  wait $! || { grep -m3 -i error build/print.txt; fail "code/print.cu could not be built, see build/print.txt"; }
  echo "$now" > build/made_from
}

pictures() { find "$OUT/$1" -name "$2" 2> /dev/null | wc -l; }
# How much of the work is done once so many pictures are drawn, in thousandths: those with fire take longer
DONE=(0 37 75 125 169 228 274 343 479 569 651 744 842 941 1000)

draw() {
  [ "$(pictures light 'l_*.half')" -ge $FRAMES ] && return
  local had; had=$(pictures light 'l_*.half')
  [ "$had" -gt 0 ] && say "$had of $FRAMES pictures are there already; the blast is calculated again up to there, which is quicker than drawing it"
  say "calculating and drawing (the first half a minute nothing seems to happen)"
  build/film $WORDS "hull=$HERE/data/hull" "camera=$OUT/camera.txt" "out=$OUT/light" 0-$((FRAMES - 1)) > "$OUT/film.txt" 2>&1 &
  local pid=$! began=$SECONDS told=0 n first=""
  trap 'kill $pid 2> /dev/null' EXIT
  while kill -0 $pid 2> /dev/null; do
    sleep 2
    n=$(pictures light 'l_*.half')
    [ -z "$first" ] && [ "$n" -gt "$had" ] && first=$SECONDS base=$n
    if [ $((SECONDS - told)) -ge 20 ] && [ -n "$first" ] && [ "$n" -gt "$base" ]; then
      local i=$((n / 13)) j=$((base / 13)); local done_=$((DONE[i] + (DONE[i + 1] - DONE[i]) * (n % 13) / 13)) was=$((DONE[j] + (DONE[j + 1] - DONE[j]) * (base % 13) / 13))
      [ $n -lt $FRAMES ] && [ $done_ -gt $was ] && say "picture $n of $FRAMES, about $(clock $(((SECONDS - first) * (1000 - done_) / (done_ - was)))) left"
      told=$SECONDS
    fi
  done
  trap - EXIT
  wait $pid && [ "$(pictures light 'l_*.half')" -ge $FRAMES ] && { say "all pictures drawn in $(clock $((SECONDS - began)))"; return; }
  grep -q 'out of memory' "$OUT/film.txt" && fail "the card has too little memory for this. Put a smaller number for CELLS into settings.txt, for example 256."
  grep -q 'cannot write' "$OUT/film.txt" && fail "the disk is full. Delete old folders in out/, or take a larger disk, then start this again."
  tail -3 "$OUT/film.txt"; fail "the calculation broke off, see $OUT/film.txt. Start it again, and it goes on where it stopped."
}

work() {
  MODE=$1
  local began=$SECONDS
  check $([ "$MODE" = final ] && echo 18 || echo 3) && build
  local plan; plan=$(python3 scene.py plan "$MODE" "$GB" "$OUT") || fail "$plan"
  WORDS=$(head -1 <<< "$plan"); say "$NAME: $(tail -1 <<< "$plan")"
  say "the film will be $FILM"
  # other code or another card: what is there already would not go with it
  local now; now=$(echo "$WORDS" | cksum; cat build/made_from)
  [ "$(cat "$OUT/made_from" 2> /dev/null)" = "$now" ] || { rm -rf "$OUT/light" "$OUT/pictures" "$OUT"/light.txt; echo "$now" > "$OUT/made_from"; }
  mkdir -p "$OUT/light" "$OUT/pictures"
  draw
  say "setting the lens and developing the pictures"
  build/print -measure "$OUT/light" 0-$((FRAMES - 1)) > "$OUT/light.txt" || fail "the pictures of light cannot be read. Delete $OUT and start again."
  grep -qi nan "$OUT/light.txt" && fail "a picture has a place without valid light. Delete $OUT and start again, perhaps with another SEED."
  python3 scene.py lens "$OUT" || fail "the lens could not be set."
  build/print "$OUT/pictures" "$OUT/camera.txt" "$OUT/lens.txt" "$OUT/light" 0-$((FRAMES - 1)) > "$OUT/print.txt" 2>&1 && [ "$(pictures pictures 'f_*.png')" -ge $FRAMES ] || { tail -3 "$OUT/print.txt"; fail "the pictures could not be developed (is the disk full?)"; }
  say "making the film"
  ffmpeg -v error -nostdin -y -framerate 24 -i "$OUT/pictures/f_%05d.png" -vf "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p" -c:v libx264 -preset medium -crf 15 -maxrate 100M -bufsize 200M \
    -color_primaries bt709 -color_trc bt709 -colorspace bt709 -color_range tv -movflags +faststart "$OUT/part.mp4" || fail "ffmpeg could not make the film"
  [ "$(ffprobe -v error -count_packets -select_streams v -show_entries stream=nb_read_packets -of csv=p=0 "$OUT/part.mp4" | tr -dc 0-9)" = $FRAMES ] || fail "the film is not whole"
  mv "$OUT/part.mp4" "$FILM" && rm -rf "$OUT/light"
  say "done in $(clock $((SECONDS - began))): $FILM"
}

finish() {
  echo
  echo "The film: $FILM ($(($(stat -c %s "$FILM") / 1000000)) MB)"
  if [ "$MODE" = preview ]; then
    echo "Copy it home and check it. Next: bash run.sh final"
  else
    echo "Copy it home and check that it plays. Then terminate the Pod, or it goes on costing money."
  fi
}

MODE=$1
case $MODE in
preview | final) ;;
check) mkdir -p out; check 3; say "this computer can make $([ "$GB" -ge 90 ] && echo "the full film in 4K" || { [ "$GB" -ge 23 ] && echo "the full film, but not in 4K" || echo "the preview only"; })"; exit ;;
status) MODE=""; LAST=$(ls -t out/*/progress.txt 2> /dev/null | head -1); [ -n "$LAST" ] && { tail -4 "$LAST"; exit; }; echo "nothing has been started yet"; exit ;;
*) sed -n 2,7p "$0"; exit 1 ;;
esac
NAME=$(python3 scene.py name "$MODE") || exit 1
OUT=$HERE/out/$NAME FILM=$HERE/out/$NAME.mp4
mkdir -p "$OUT"
[ "$2" = --work ] && { work "$MODE"; exit; }
[ -s "$FILM" ] && { echo "This one is finished already. Change something in settings.txt for another, or delete the film to make it again."; finish; exit; }
(flock -n 9 || { echo "Something is being made already:"; exit 1; }) 9> out/busy && {
  : > "$OUT/progress.txt"
  setsid nohup flock -n out/busy bash "$0" "$MODE" --work > "$OUT/progress.txt" 2>&1 < /dev/null &
  sleep 1
}
LAST=$(ls -t out/*/progress.txt | head -1)
tail -n +1 -f "$LAST" & TAIL=$!
trap 'kill $TAIL 2> /dev/null' EXIT
while ! flock -n out/busy true; do sleep 1; done
sleep 1; kill $TAIL 2> /dev/null; wait $TAIL 2> /dev/null; trap - EXIT
[ -s "$FILM" ] && finish || exit 1
