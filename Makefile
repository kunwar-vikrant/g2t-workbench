.PHONY: test demo serve

test:
	PYTHONPATH=src python3 -m unittest discover -s tests -v

demo:
	PYTHONPATH=src python3 -m g2t analyze examples/demo_case.json --output outputs/demo_result.json

serve:
	PYTHONPATH=src python3 -m g2t serve
