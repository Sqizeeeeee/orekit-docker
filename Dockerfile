# Dockerfile
FROM python:3.11-slim-bullseye

WORKDIR /app

# Устанавливаем системные зависимости
RUN apt-get update && apt-get install -y \
    openjdk-17-jre-headless \
    wget \
    unzip \
    curl \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Скачиваем и распаковываем данные Orekit
RUN wget -O /tmp/orekit-data.zip \
    https://gitlab.orekit.org/orekit/orekit-data/-/archive/main/orekit-data-main.zip && \
    unzip /tmp/orekit-data.zip -d /tmp/ && \
    mv /tmp/orekit-data-main /app/orekit-data && \
    rm /tmp/orekit-data.zip

# Устанавливаем переменные окружения для Java
ENV JAVA_HOME=/usr/lib/jvm/java-17-openjdk-amd64
ENV OREKIT_DATA=/app/orekit-data
ENV PATH="${JAVA_HOME}/bin:${PATH}"

# Копируем requirements и устанавливаем Python пакеты
COPY req.txt .
RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir -r req.txt

# Копируем исходный код
COPY src/ ./src/

# Команда по умолчанию
CMD ["python", "src/main.py"]