// Run by run_fiji.py right after the user's script (a second --run): ends the JVM even if
// non-daemon threads are left behind, e.g. ImageJ 1.54's ij.util.ThreadUtil pool, which
// any ImageJ filter (median, ...) starts and never shuts down.
System.exit(0)
