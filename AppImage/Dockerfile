FROM debian:buster

ARG force_glibc_link=1
ENV force_glibc_link=${force_glibc_link}

# bullseye+ needs sed line editing sources.list

RUN set -eux; \
    sed -r -i 's|(security\|deb).debian.org|archive.debian.org|g' /etc/apt/sources.list; \
    echo 'deb http://archive.debian.org/debian buster-backports main' >> /etc/apt/sources.list; \
    apt-get update; \
    apt-get install -y \
            wget \
            file \
            git \
            build-essential \
            pkg-config \
            libx11-dev \
            libxrandr-dev \
            libxcursor-dev \
            libxfixes-dev \
            libxi-dev \
            libxss-dev \
            libxtst-dev \
            libxext-dev \
            libxkbcommon-dev \
            libdrm-dev \
            libgbm-dev \
            libwayland-dev \
            libwayland-client0 \
            libxkbcommon-x11-dev \
            libgl1-mesa-dev \
            libgles2-mesa-dev \
            libegl1-mesa-dev \
            libdbus-1-dev \
            libibus-1.0-dev \
            libudev-dev \
            libfribidi-dev \
            libthai-dev \
            libasound2-dev \
            libpulse-dev \
            libaudio-dev \
            libjack-dev \
            libusb-1.0-0-dev; \
     apt-get install -y -t buster-backports cmake; \
     mkdir /build

COPY build-SDL3.sh force_link_glibc_*.h /build

RUN  cd /build && ./build-SDL3.sh ${force_glibc_link}

WORKDIR /build
CMD AppImage/run-in-docker.sh ${force_glibc_link}
