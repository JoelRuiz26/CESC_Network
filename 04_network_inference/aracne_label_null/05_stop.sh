#!/bin/bash
# Stops the run (serial launcher or parallel slots, and java). SIGKILL keeps the
# temp dirs, so partial networks resume from their finished bootstraps on relaunch.
W=/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full
for f in launch.pgid extra.pgid; do [ -s $W/logs/$f ] && kill -KILL -- -$(cat $W/logs/$f) 2>/dev/null; done
