package fijijgo;

import java.util.HashMap;
import java.util.Map;
import java.util.prefs.AbstractPreferences;
import java.util.prefs.Preferences;
import java.util.prefs.PreferencesFactory;

/**
 * Java preferences kept in memory only, for the lifetime of the JVM.
 * <p>
 * Activated with {@code -Djava.util.prefs.PreferencesFactory=fijijgo.InMemoryPreferences}.
 * SciJava persists script/command inputs in the Java preferences (the Windows registry,
 * shared with the desktop Fiji). With this factory a CLI run neither reads stale values
 * from previous runs nor overwrites the values remembered by the desktop Fiji.
 */
public class InMemoryPreferences implements PreferencesFactory {

	private static final Preferences USER = new Node(null, "");
	private static final Preferences SYSTEM = new Node(null, "");

	@Override
	public Preferences userRoot() {
		return USER;
	}

	@Override
	public Preferences systemRoot() {
		return SYSTEM;
	}

	private static final class Node extends AbstractPreferences {

		private final Map<String, String> values = new HashMap<>();
		private final Map<String, Node> children = new HashMap<>();

		Node(Node parent, String name) {
			super(parent, name);
		}

		@Override
		protected void putSpi(String key, String value) {
			values.put(key, value);
		}

		@Override
		protected String getSpi(String key) {
			return values.get(key);
		}

		@Override
		protected void removeSpi(String key) {
			values.remove(key);
		}

		@Override
		protected void removeNodeSpi() {
			((Node) parent()).children.remove(name());
		}

		@Override
		protected String[] keysSpi() {
			return values.keySet().toArray(new String[0]);
		}

		@Override
		protected String[] childrenNamesSpi() {
			return children.keySet().toArray(new String[0]);
		}

		@Override
		protected AbstractPreferences childSpi(String name) {
			return children.computeIfAbsent(name, n -> new Node(this, n));
		}

		@Override
		protected void syncSpi() {}

		@Override
		protected void flushSpi() {}
	}
}
