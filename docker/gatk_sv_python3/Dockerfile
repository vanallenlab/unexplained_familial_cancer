FROM us.gcr.io/broad-dsde-methods/gatk-sv/sv-pipeline:2023-04-19-v0.27.1-beta-25c08b59

USER root

RUN sed -i 's/^deb /# deb /' /etc/apt/sources.list.d/google-cloud-sdk.list 2>/dev/null || true && \
    apt-get update && \
    apt-get install -y python3 && \
    ln -sf /usr/bin/python3 /usr/bin/python && \
    rm -rf /var/lib/apt/lists/*

RUN python3 --version