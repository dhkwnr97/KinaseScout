## KinaseScout v0.6.0 Research Preview

Download **KinaseScout-ChatGPT-0.6.0.zip** or **KinaseScout-Claude-0.6.0.zip** from Assets. In your desktop app choose Plugins → Add → Upload plugin, select the matching ZIP and enable it. Use a session that can execute Python 3.11+ with NumPy and RDKit. The skill runs locally in the host execution environment without a separate MCP server. A chat-only session cannot run the engine.

Try “Use KinaseScout to compare gefitinib on PKIS2 and KiRHub. Three assays each.” For confidential structures, attach a one-row SMILES CSV or a single SDF instead of using a public lookup. Check the host's privacy settings before sharing compounds.

The original PKIS1 default is preserved. Explicit comparisons use eight independent single-dose panels, including a conservative PKIS1 subset. The budget applies per panel. Exact-structure KCGS and Kinobeads annotations do not affect rank. Custom Mode A supports complete single-condition bundles. Scores are exploratory priorities, not probabilities. No prospective improvement is claimed.

[Reference data and attribution](https://doi.org/10.5281/zenodo.25735105) · [Software](https://github.com/dhkwnr97/KinaseScout). Source-specific terms apply to bundled data. The MIT license covers software only.

Both extracted plugin runners were tested with the PKIS1 demo and a two-panel structure query. Host GUI acceptance remains unverified.
