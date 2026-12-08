FROM python:3.13-slim

WORKDIR /app
COPY pyproject.toml README.md ./
COPY src ./src
COPY static ./static
COPY schemas ./schemas
COPY examples ./examples

ENV PYTHONPATH=/app/src
EXPOSE 8787
USER 65532:65532
CMD ["python", "-m", "g2t", "serve", "--host", "0.0.0.0", "--port", "8787"]
