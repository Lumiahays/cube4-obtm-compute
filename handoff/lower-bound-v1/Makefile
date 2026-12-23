.PHONY: check regenerate

check:
	mkdir -p build
	python3 -B src/order.py > build/order.txt
	diff -u data/order.txt build/order.txt
	python3 -B src/verify.py > build/counts.txt
	diff -u data/counts.txt build/counts.txt
	python3 -B src/centres.py > build/centres.txt
	diff -u data/centres.txt build/centres.txt
	python3 -B src/crosscheck.py > build/crosscheck.txt
	diff -u data/crosscheck.txt build/crosscheck.txt

regenerate:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/relations.cpp -o build/relations
	$(CXX) -std=c++20 -O3 -march=native src/extend.cpp -o build/extend
	build/relations 6 > build/raw
	python3 -B src/reduce.py < build/raw > build/six.txt
	cmp data/six.txt build/six.txt
	build/extend 7 build/six.txt > build/main7
	build/extend 7 build/six.txt stabilizers > build/self
	LC_ALL=C sort build/main7 build/self | LC_ALL=C sort -u -k1,1 > build/seven.txt
	cmp data/seven.txt build/seven.txt

.PHONY: check-centres check-caps
check-caps:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/protected.cpp -o build/protected
	python3 -B src/masks.py > build/masks.txt
	build/protected < build/masks.txt > build/protected.txt
	cmp data/protected.txt build/protected.txt
	python3 -B src/bounds.py > build/bounds.txt
	diff -u data/bounds.txt build/bounds.txt

check-centres:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native -fopenmp src/joint.cpp -o build/joint
	OMP_NUM_THREADS=2 build/joint 0 11 > build/control.txt
	cmp data/control.txt build/control.txt
	OMP_NUM_THREADS=2 build/joint 8 13 > build/triple.txt
	cmp data/triple.txt build/triple.txt
	python3 -B src/prefix.py > build/prefix.txt
	cmp data/prefix.txt build/prefix.txt
	python3 -B src/check_joint.py > build/joint-results.txt
	diff -u data/joint-results.txt build/joint-results.txt

.PHONY: check-tracker check-reverse check-results
check-tracker:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/track.cpp -o build/track
	python3 -B src/track.py 0 > build/t0
	build/track < build/t0 > build/check-0.txt
	python3 -B src/track.py 1 > build/t1
	build/track < build/t1 > build/check-1.txt
	python3 -B src/test_extensions.py
	python3 -B src/track.py expanded > build/expanded
	build/track < build/expanded > build/track.txt
	cmp data/track.txt build/track.txt

check-reverse:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native -fopenmp src/backward.cpp -o build/backward
	OMP_NUM_THREADS=2 build/backward > build/backward.txt
	cmp data/backward.txt build/backward.txt

check-results:
	mkdir -p build
	python3 -B src/sparse_bounds.py > build/sparse-bounds.txt
	diff -u data/sparse-bounds.txt build/sparse-bounds.txt
	python3 -B src/renewal.py > build/renewal.txt
	diff -u data/renewal.txt build/renewal.txt

.PHONY: check-eight check-hist check-ranking
check-eight:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	sha256sum -c data/eight.sha256
	python3 -B src/verify_eight.py
	$(CXX) -std=c++20 -O3 -march=native src/depth8.cpp -o build/depth8
	build/depth8 > build/depth8.txt
	cmp data/depth8.txt build/depth8.txt
	$(CXX) -std=c++20 -O3 -march=native src/continuations.cpp -lgmpxx -lgmp -o build/continuations
	build/continuations > build/continuations.txt
	cmp data/depth8.txt build/continuations.txt
	$(CXX) -std=c++20 -O3 -march=native src/eight_transfer.cpp -o build/eight_transfer
	python3 -B src/track.py expanded > build/expanded
	build/eight_transfer < build/expanded > build/trans8.txt
	cmp data/trans8.txt build/trans8.txt
	$(CXX) -std=c++20 -O3 -march=native src/minimal.cpp -o build/minimal
	build/minimal > build/minimal.txt
	cmp data/minimal.txt build/minimal.txt
	build/minimal 8 > build/minimal8.txt
	cmp data/minimal8.txt build/minimal8.txt

check-hist:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native -fopenmp src/distribution.cpp -o build/distribution
	OMP_NUM_THREADS=2 build/distribution forward > build/fwd.txt
	cmp data/forward-hist.txt build/fwd.txt
	OMP_NUM_THREADS=2 build/distribution reverse > build/rev.txt
	cmp data/reverse-hist.txt build/rev.txt

check-ranking:
	mkdir -p build
	python3 -B src/test_rearrange.py
	python3 -B src/combined.py > build/combined.txt
	diff -u data/combined.txt build/combined.txt
	python3 -B src/rearrange.py > build/rearrange.txt
	diff -u data/rearrange.txt build/rearrange.txt

.PHONY: check-coupled check-dots
check-coupled:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native -fopenmp src/check_turns.cpp -o build/check_turns
	build/check_turns > build/turns.txt
	python3 -B src/check_turns.py
	$(CXX) -std=c++20 -O3 -march=native -fopenmp src/coupled.cpp -o build/coupled
	OMP_NUM_THREADS=2 build/coupled > build/coupled.txt
	cmp data/coupled.txt build/coupled.txt

check-dots:
	mkdir -p build
	python3 -B src/coupled.py > build/dots.txt
	diff -u data/dots.txt build/dots.txt

.PHONY: check-forest check-budget
check-forest:
	mkdir -p build
	python3 -B src/test_forest.py
	python3 -B src/forest.py > build/forest.txt
	diff -u data/forest.txt build/forest.txt

check-budget:
	mkdir -p build
	python3 -B src/budget.py > build/budget.txt
	diff -u data/budget.txt build/budget.txt

.PHONY: check-paired check-adaptive
check-paired:
	mkdir -p build
	python3 -B src/paired.py > build/paired.txt
	cmp data/paired.txt build/paired.txt
	python3 -B src/test_paired.py

check-adaptive:
	mkdir -p build
	python3 -B src/adaptive.py > build/adaptive.txt
	diff -u data/adaptive.txt build/adaptive.txt
	python3 -B src/relaxation.py > build/relaxation.txt
	diff -u data/relaxation.txt build/relaxation.txt

.PHONY: check-spatial check-spatial-raw
check-spatial:
	mkdir -p build
	python3 -B src/test_spatial.py
	python3 -B src/tilted.py > build/tilted.txt
	diff -u data/tilted.txt build/tilted.txt
	python3 -B src/price_limit.py > build/price-limit.txt
	diff -u data/price-limit.txt build/price-limit.txt

# Rebuild the two tables of pair counts, independent direct check and
# reverse walk. OpenMP is optional. Avoid simultaneous memory-heavy runs.
check-spatial-raw:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	python3 -c "import hashlib, pathlib as p; assert hashlib.sha256(p.Path('build/eight.txt').read_bytes()).hexdigest()==p.Path('data/eight.sha256').read_text().split()[0]"
	python3 -B src/verify_eight.py
	$(CXX) -std=c++20 -O3 -march=native src/padded.cpp -o build/padded
	build/padded > build/padded.txt
	cmp data/padded.txt build/padded.txt
	$(CXX) -std=c++20 -O3 -march=native src/boundary_pairs.cpp -o build/boundary_pairs
	build/boundary_pairs > build/boundary-pairs.txt
	cmp data/boundary-pairs.txt build/boundary-pairs.txt
	$(CXX) -std=c++20 -O3 -march=native src/check_spatial.cpp -o build/check_spatial
	build/check_spatial > build/check-spatial.txt
	cmp data/check-spatial.txt build/check-spatial.txt
	$(CXX) -std=c++20 -O3 -march=native $(OMPFLAGS) src/spatial.cpp -o build/spatial
	OMP_NUM_THREADS=2 build/spatial > build/spatial.txt
	PYTHONPATH=src python3 -B -c "from tilted import spatial_bytes,ROOT; assert spatial_bytes()==(ROOT/'build/spatial.txt').read_bytes()"

.PHONY: check-directional check-directional-raw
check-directional:
	mkdir -p build
	python3 -B src/test_direction.py
	python3 -B src/directional.py > build/directional.txt
	diff -u data/directional.txt build/directional.txt

# This target also regenerates the eight-move rules used by both tables.
# The accumulator in weighted_walk is single-threaded.
check-directional-raw:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	python3 -c "import hashlib, pathlib as p; assert hashlib.sha256(p.Path('build/eight.txt').read_bytes()).hexdigest()==p.Path('data/eight.sha256').read_text().split()[0]"
	python3 -B src/verify_eight.py
	python3 -B src/direction.py > build/direction.txt
	$(CXX) -std=c++20 -O3 -march=native -DDIRECTIONAL src/padded.cpp -o build/w-padded
	build/w-padded < build/direction.txt > build/w-padded.txt
	cmp data/directional-padded.txt build/w-padded.txt
	$(CXX) -std=c++20 -O3 -march=native -DDIRECTIONAL src/boundary_pairs.cpp -o build/w-boundary_pairs
	build/w-boundary_pairs < build/direction.txt > build/w-boundary_pairs.txt
	cmp data/directional-pairs.txt build/w-boundary_pairs.txt
	$(CXX) -std=c++20 -O3 -march=native -DDIRECTIONAL src/check_spatial.cpp -o build/w-check
	build/w-check < build/direction.txt > build/w-check.txt
	cmp data/check-directional.txt build/w-check.txt
	$(CXX) -std=c++20 -O3 -march=native src/weighted_walk.cpp -o build/weighted_walk
	build/weighted_walk < build/direction.txt > build/weighted-walk.txt
	PYTHONPATH=src python3 -B -c "from directional import weighted_bytes,ROOT; assert weighted_bytes()==(ROOT/'build/weighted-walk.txt').read_bytes()"

.PHONY: check-returns check-returns-raw
check-returns:
	mkdir -p build
	python3 -B src/test_returns.py
	python3 -B src/returns.py > build/return-bounds.txt
	diff -u data/return-bounds.txt build/return-bounds.txt

check-returns-raw:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	python3 -c "import hashlib, pathlib as p; assert hashlib.sha256(p.Path('build/eight.txt').read_bytes()).hexdigest()==p.Path('data/eight.sha256').read_text().split()[0]"
	python3 -B src/verify_eight.py
	python3 -B src/direction.py > build/direction.txt
	$(CXX) -std=c++20 -O3 -march=native src/return_walk.cpp -o build/return_walk
	build/return_walk < build/direction.txt > build/returns.txt
	cmp data/returns.txt build/returns.txt
	$(CXX) -std=c++20 -O3 -march=native src/check_returns.cpp -o build/check_returns
	build/check_returns
	$(CXX) -std=c++20 -O3 -march=native src/return_price.cpp -o build/return_price
	build/return_price < build/direction.txt > build/short-cost.txt
	PYTHONPATH=src python3 -B -c "from returns import costs_raw,ROOT; assert costs_raw()==(ROOT/'build/short-cost.txt').read_bytes()"

.PHONY: check-transport check-transport-raw
check-transport:
	mkdir -p build
	python3 -B src/test_nearby.py
	python3 -B src/transport.py > build/transport.txt
	diff -u data/transport.txt build/transport.txt

# Regenerate the compressed action tables and the directional prices.
check-transport-raw:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	python3 -c "import hashlib, pathlib as p; assert hashlib.sha256(p.Path('build/eight.txt').read_bytes()).hexdigest()==p.Path('data/eight.sha256').read_text().split()[0]"
	python3 -B src/verify_eight.py
	python3 -B src/nearby.py > build/nearby.txt
	PYTHONPATH=src python3 -B -c 'from nearby import export_counts; export_counts()' > build/near-counts.txt
	$(CXX) -std=c++20 -O3 -march=native src/factor_classes.cpp -o build/factor_classes
	build/factor_classes > build/classes.txt
	cmp data/near-classes.txt build/classes.txt
	$(CXX) -std=c++20 -O3 -march=native src/near_transfer.cpp -o build/near_transfer
	build/near_transfer < build/nearby.txt > build/large-map.txt
	cmp data/near-map.txt build/large-map.txt
	$(CXX) -std=c++20 -O3 -march=native src/near_price.cpp -o build/near_price
	build/near_price < build/near-counts.txt > build/large-prices.txt
	PYTHONPATH=src python3 -B -c "from transport import price_bytes,ROOT; assert price_bytes()==(ROOT/'build/large-prices.txt').read_bytes()"

.PHONY: check-reentry check-reentry-raw
check-reentry:
	mkdir -p build
	python3 -B src/test_reentry.py
	python3 -B src/reentry.py > build/reentry.txt
	diff -u data/reentry.txt build/reentry.txt
	python3 -B src/clip_limit.py > build/clip-limit.txt
	diff -u data/clip-limit.txt build/clip-limit.txt

# Rebuild the two additional tables. The old price histograms are reused.
check-reentry-raw:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	python3 -c "import hashlib, pathlib as p; assert hashlib.sha256(p.Path('build/eight.txt').read_bytes()).hexdigest()==p.Path('data/eight.sha256').read_text().split()[0]"
	python3 -B src/verify_eight.py
	$(CXX) -std=c++20 -O3 -march=native src/match_factors.cpp -o build/match_factors
	build/match_factors > build/matched.txt
	diff -u data/matched.txt build/matched.txt
	PYTHONPATH=src python3 -B -c 'from nearby import model; [print(*g[0]) for g in model()[0]]' > build/probes.txt
	$(CXX) -std=c++20 -O3 -march=native src/excursions.cpp -o build/excursions
	build/excursions < build/probes.txt > build/excursions.txt
	PYTHONPATH=src python3 -B -c "from reentry import raw,ROOT; assert raw()==(ROOT/'build/excursions.txt').read_bytes()"
	$(MAKE) check-reentry

.PHONY: check-terminal check-terminal-raw
check-terminal:
	mkdir -p build
	python3 -B src/test_terminal.py
	python3 -B src/terminal.py > build/terminal-bounds.txt
	diff -u data/terminal-bounds.txt build/terminal-bounds.txt

check-terminal-raw:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/terminal.cpp -o build/terminal
	build/terminal > build/terminal.txt
	PYTHONPATH=src python3 -B -c "from terminal import raw,ROOT; assert raw()==(ROOT/'build/terminal.txt').read_bytes()"
	$(MAKE) check-terminal

.PHONY: check-face check-face-raw
check-face:
	mkdir -p build
	python3 -B src/face_check.py
	python3 -B src/test_face.py
	python3 -B src/face_bounds.py > build/face-bounds.txt
	diff -u data/face-bounds.txt build/face-bounds.txt

check-face-raw:
	mkdir -p build
	$(CXX) -std=c++20 -O3 -march=native src/face_relations.cpp -o build/face_relations
	build/face_relations > build/face-candidates.txt
	python3 -B src/face_check.py filter > build/face-rules.txt
	python3 -c "import pathlib as p,lzma; assert lzma.decompress(p.Path('data/face-rules.txt.xz').read_bytes())==p.Path('build/face-rules.txt').read_bytes()"
	$(CXX) -std=c++20 -O3 -march=native src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	python3 -c "import hashlib,pathlib as p; assert hashlib.sha256(p.Path('build/eight.txt').read_bytes()).hexdigest()==p.Path('data/eight.sha256').read_text().split()[0]"
	$(CXX) -std=c++20 -O3 -march=native src/face_count.cpp -o build/face_count
	build/face_count > build/face-counts.txt
	diff -u data/face-counts.txt build/face-counts.txt
	$(MAKE) check-face

.PHONY: check-spectrum
check-spectrum:
	mkdir -p build
	python3 -B src/spectrum.py > build/spectrum.txt
	diff -u data/spectrum.txt build/spectrum.txt

.PHONY: check-bridge check-bridge-pairs check-bridge-ranks check-bridge-raw
check-bridge:
	mkdir -p build
	python3 -B src/bridge_report.py > build/bridge-report.txt
	diff -u data/bridge-report.txt build/bridge-report.txt

check-bridge-pairs:
	mkdir -p build
	PYTHONPATH=src python3 -B -c 'from bridge_report import prepare; prepare()' > build/bridge-pairs.in
	$(CXX) -std=c++20 -O3 src/bridge_pairs.cpp -o build/bridge_pairs
	build/bridge_pairs < build/bridge-pairs.in > build/bridge-pairs.txt
	diff -u data/bridge-pairs.txt build/bridge-pairs.txt

check-bridge-ranks:
	mkdir -p build
	python3 -B src/bridge.py > build/bridge.txt
	$(CXX) -std=c++20 -O3 -pthread src/bridge.cpp -o build/bridge
	build/bridge 8 9 19 16 1 3 < build/bridge.txt
	build/bridge 8 10 19 16 2 2 < build/bridge.txt > build/bridge-small.txt
	awk '$$3<10' data/bridge-samples.txt > build/bridge-ref.txt
	diff -u build/bridge-ref.txt build/bridge-small.txt

check-bridge-raw: check-bridge-ranks check-bridge-pairs
	build/bridge 8 24 19 16 3 0 < build/bridge.txt > build/bridge-samples.txt
	build/bridge 8 72 19 16 3 1 < build/bridge.txt >> build/bridge-samples.txt
	build/bridge 72 200 19 16 3 1 < build/bridge.txt >> build/bridge-samples.txt
	diff -u data/bridge-samples.txt build/bridge-samples.txt
	$(MAKE) check-bridge

.PHONY: check-replay check-replay-scores check-replay-raw
check-replay:
	mkdir -p build
	python3 -B src/replay_report.py > build/replay-report.txt
	diff -u data/replay-report.txt build/replay-report.txt

check-replay-scores:
	mkdir -p build
	python3 -B src/score_hits.py > build/score-input.txt
	$(CXX) -std=c++20 -O3 src/score_hits.cpp -o build/score_hits
	build/score_hits fresh < build/score-input.txt > build/reference-fresh.txt
	diff -u data/reference-fresh.txt build/reference-fresh.txt

check-replay-raw: check-replay-scores check-bridge-ranks
	$(CXX) -std=c++20 -O3 src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	python3 -c "import hashlib, pathlib as p; assert hashlib.sha256(p.Path('build/eight.txt').read_bytes()).hexdigest()==p.Path('data/eight.sha256').read_text().split()[0]"
	PYTHONPATH=src python3 -B -c 'from face_check import read; [print(*r) for r in read()]' > build/face-rules.txt
	$(CXX) -std=c++20 -O3 src/colour_groups.cpp -o build/colour_groups
	build/colour_groups > build/colour-groups.txt
	$(CXX) -std=c++20 -O3 src/scan_hits.cpp -o build/scan_hits
	build/bridge 8 72 19 16 3 4 < build/bridge.txt > build/replayed.txt
	build/bridge 72 136 19 16 3 4 < build/bridge.txt >> build/replayed.txt
	build/bridge 136 200 19 16 3 4 < build/bridge.txt >> build/replayed.txt
	build/scan_hits < build/replayed.txt > build/hit-witnesses.txt
	python3 -B src/replay_check.py > build/replay-results.txt
	diff -u data/replay-results.txt build/replay-results.txt
	build/score_hits < build/score-input.txt > build/score-hits.txt
	diff -u data/score-hits.txt build/score-hits.txt
	build/bridge 200 392 19 16 3 5 < build/bridge.txt > build/validation.txt
	build/scan_hits < build/validation.txt > build/validation-witnesses.txt
	python3 -B src/replay_check.py fresh > build/validation-results.txt
	diff -u data/validation-results.txt build/validation-results.txt
	build/score_hits audit < build/score-input.txt > build/validation-audit.txt
	awk 'NR>2 {print $$1,$$2,$$3,$$4}' build/validation-audit.txt > build/validation-cpp.txt
	awk '$$1=="fixed" {print $$2,$$3,$$4,$$5}' build/validation-results.txt > build/validation-python.txt
	diff -u build/validation-python.txt build/validation-cpp.txt
	$(MAKE) check-replay

.PHONY: check-tail check-tail-raw
check-tail:
	mkdir -p build
	python3 -B src/tail_bounds.py > build/tail-bounds.txt
	diff -u data/tail-bounds.txt build/tail-bounds.txt
	python3 -B src/tail_obstruction.py > build/tail-obstruction.txt
	diff -u data/tail-obstruction.txt build/tail-obstruction.txt

check-tail-raw: check-tail
	python3 -B src/score_hits.py > build/tail-input.txt
	$(CXX) -std=c++20 -O3 -fsanitize=signed-integer-overflow -fno-sanitize-recover=all src/tail.cpp -o build/tail
	build/tail < build/tail-input.txt > build/tail.txt
	diff -u data/tail.txt build/tail.txt
	$(CXX) -std=c++20 -O3 src/tail_prefix.cpp -o build/tail_prefix
	build/tail_prefix 3 > build/tail-small.txt
	python3 -B src/test_tail.py
	build/tail_prefix > build/tail-prefix.txt
	diff -u data/tail-prefix.txt build/tail-prefix.txt

.PHONY: check-poly check-sos-raw check-hinge-raw check-poly-raw
check-poly:
	mkdir -p build
	python3 -B src/sos_summary.py > build/sos-summary.txt
	diff -u data/sos-summary.txt build/sos-summary.txt
	python3 -B src/hinge_bound.py > build/hinge-bound.txt
	diff -u data/hinge-bound.txt build/hinge-bound.txt
	python3 -B src/poly.py check data/poly-data.txt > build/poly-report.txt
	diff -u data/poly-report.txt build/poly-report.txt

check-sos-raw: check-poly
	$(CXX) -std=c++20 -O3 src/overlap.cpp -o build/overlap
	build/overlap > build/eight.txt
	python3 -c "import hashlib, pathlib as p; assert hashlib.sha256(p.Path('build/eight.txt').read_bytes()).hexdigest()==p.Path('data/eight.sha256').read_text().split()[0]"
	PYTHONPATH=src python3 -B -c 'from face_check import read; [print(*r) for r in read()]' > build/face-rules.txt
	$(CXX) -std=c++20 -O3 src/sos_marks.cpp -o build/sos_marks
	build/sos_marks
	python3 -B src/sos.py prepare > build/sos-input.txt
	$(CXX) -std=c++20 -O3 -march=native src/sos_walk.cpp -o build/sos_walk
	build/sos_walk < build/sos-input.txt
	python3 -B src/sos_verify.py
	python3 -B src/sos.py atoms > build/sos-atoms.txt
	diff -u data/sos-atoms.txt build/sos-atoms.txt
	python3 -B src/sos.py matrix 162 100 > build/gram-162
	$(CXX) -std=c++20 -O3 src/sos_check.cpp -o build/sos_check
	build/sos_check < build/gram-162 > build/sos-check.txt
	diff -u data/sos-check.txt build/sos-check.txt

check-hinge-raw: check-poly
	python3 -B src/score_hits.py > build/hinge-input.txt
	$(CXX) -std=c++20 -O3 -march=native -ftrapv src/hinge.cpp -o build/hinge
	build/hinge < build/hinge-input.txt > build/hinge.txt
	diff -u data/hinge.txt build/hinge.txt

check-poly-raw: check-replay-raw
	$(CXX) -std=c++20 -O3 -march=native src/poly_score.cpp -o build/poly_score
	build/bridge 392 512 19 16 3 5 < build/bridge.txt > build/polyfresh.txt
	build/scan_hits < build/polyfresh.txt > build/polyfresh-witnesses.txt
	build/poly_score build/replayed.txt build/hit-witnesses.txt < build/score-input.txt > build/train-s.txt
	build/poly_score build/validation.txt build/validation-witnesses.txt < build/score-input.txt > build/val-s.txt
	build/poly_score build/polyfresh.txt build/polyfresh-witnesses.txt < build/score-input.txt > build/fresh-s.txt
	for seed in 150328 205864 352104; do build/poly_score reference $$seed < build/score-input.txt > build/ref-$$seed.txt; done
	python3 -B src/poly.py pilot > build/poly-grid.txt
	python3 -B src/poly.py collect > build/poly-data.txt
	diff -u data/poly-data.txt build/poly-data.txt
	$(MAKE) check-poly

.PHONY: check-block check-block-scores check-block-raw
check-block:
	mkdir -p build
	python3 -B src/block_report.py > build/block-report.txt
	diff -u data/block-report.txt build/block-report.txt

check-block-scores:
	mkdir -p build
	python3 -B src/score_hits.py > build/score-input.txt
	$(CXX) -std=c++20 -O3 -march=native -ftrapv src/block.cpp -o build/banded
	build/banded < build/score-input.txt > build/band-test.txt
	diff -u data/band-test.txt build/band-test.txt
	python3 -B src/block_test.py

# Rebuild old hits, then the independent larger groups. Run serially.
check-block-raw: check-poly-raw
	$(MAKE) check-block-scores
	python3 -B src/bridge.py 512 > build/block-bridge.txt
	build/bridge 0 96 20 18 3 5 < build/block-bridge.txt > build/block-new.txt
	build/scan_hits < build/block-new.txt > build/block-witnesses.txt
	build/banded build/replayed.txt build/hit-witnesses.txt < build/score-input.txt > build/band-train.txt
	build/banded build/validation.txt build/validation-witnesses.txt < build/score-input.txt > build/band-val.txt
	build/banded build/polyfresh.txt build/polyfresh-witnesses.txt < build/score-input.txt > build/band-fresh.txt
	build/banded build/block-new.txt build/block-witnesses.txt < build/score-input.txt > build/band-repeat.txt
	python3 -B src/block_report.py collect > build/block-rows.txt
	diff -u data/block-rows.txt build/block-rows.txt
	python3 -B src/replay_check.py block > build/block-audit.txt
	diff -u data/block-audit.txt build/block-audit.txt
	$(MAKE) check-block

.PHONY: check-p check-p-control check-p-raw
check-p:
	mkdir -p build
	python3 -B src/pbound.py > build/pbound.txt
	diff -u data/pbound.txt build/pbound.txt

check-p-control: check-p
	mkdir -p build/pcontrol/build build/pcontrol/large/build
	$(CXX) -std=c++20 -O3 -march=native src/pfront.cpp -o build/pfront
	cd build/pcontrol && ../pfront 2 0 2 5 0 0 0 > small
	cd build/pcontrol/large && ../../pfront 6 0 0 0 0 0 0 0 0 > control
	python3 -B src/test_pfront.py
	python3 -B src/score_hits.py > build/score-input.txt
	python3 -B src/pweight.py > build/pcolumns.txt
	diff -u data/pcolumns.txt build/pcolumns.txt

check-p-raw: check-p-control
	build/pfront 6 0 0 0 0 0 2 43 940 20400 450000 9900000 219000000 4820000000 0 0 0 > build/pfront.txt
	diff -u data/pfront.txt build/pfront.txt
	$(CXX) -std=c++20 -O3 -march=native src/psuffix.cpp -o build/psuffix
	build/psuffix > build/psuffix.txt
	diff -u data/psuffix.txt build/psuffix.txt
	$(CXX) -std=c++20 -O3 -march=native src/pdot.cpp -o build/pdot
	build/pdot > build/pdot.txt
	diff -u data/pdot.txt build/pdot.txt
