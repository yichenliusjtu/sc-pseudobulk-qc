.PHONY: demo test clean

demo:
	PYTHONPATH=src python run_demo.py --config configs/default.yaml --output artifacts

test:
	PYTHONPATH=src pytest -q

clean:
	rm -rf artifacts .pytest_cache
