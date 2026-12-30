#!/bin/sh
# Inside strict confinement XDG_RUNTIME_DIR points at
# /run/user/<uid>/snap.iris-coating, but the Wayland compositor socket
# lives in the parent runtime dir. winit then fails with
# WaylandError(Connection(NoCompositor)) before trying X11.
# Point WAYLAND_DISPLAY at the real socket when it exists there;
# otherwise unset it so winit falls back to X11.
if [ -n "$WAYLAND_DISPLAY" ] && [ -n "$XDG_RUNTIME_DIR" ]; then
  case "$WAYLAND_DISPLAY" in
    /*) sock="$WAYLAND_DISPLAY" ;;
    *)  sock="$XDG_RUNTIME_DIR/$WAYLAND_DISPLAY" ;;
  esac
  if [ ! -S "$sock" ]; then
    parent=$(dirname "$XDG_RUNTIME_DIR")
    base=$(basename "$WAYLAND_DISPLAY")
    if [ -S "$parent/$base" ]; then
      WAYLAND_DISPLAY="$parent/$base"
      export WAYLAND_DISPLAY
    else
      unset WAYLAND_DISPLAY
    fi
  fi
fi
exec "$SNAP/bin/iris-gui" "$@"
