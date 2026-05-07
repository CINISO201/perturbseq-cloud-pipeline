FROM python:3.10-slim

RUN pip install pandas numpy scipy

WORKDIR /workspace
COPY scripts/ ./scripts/

CMD ["python", "scripts/run_perturbseq.py", "--help"]
