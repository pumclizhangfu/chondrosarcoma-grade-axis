.PHONY: replay verify manifest

replay:
	python3 reproducibility/replay_frozen_external_model.py

verify:
	python3 scripts/repository/verify_public_release.py

manifest:
	python3 scripts/repository/build_manifest.py

