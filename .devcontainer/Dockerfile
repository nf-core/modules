FROM mcr.microsoft.com/devcontainers/base:noble@sha256:88171bb581e19bbb45db77a16a3a5475e2f9ddce025b044c2e5a69a6a1e24fa1

COPY --from=ghcr.io/prefix-dev/pixi:0.86.0@sha256:6cfb5a02a0574a627495fd4b31e639342f8888d4fd54430072e09307c10f8a50 /usr/local/bin/pixi /usr/local/bin/pixi

RUN pixi info \
    && mkdir -p /usr/local/etc/vscode-dev-containers \
    && echo "Welcome to nf-core/modules devcontainer!" > /usr/local/etc/vscode-dev-containers/first-run-notice.txt

USER vscode
WORKDIR /home/vscode

RUN printf '%s\n' \
    'export PROMPT_DIRTRIM=2' \
    "export PS1='\[\e[3;36m\]\w ->\[\e[0m\] '" \
    'eval "$(pixi completion -s bash)"' \
    'if [ -d .pixi/envs/default ]; then eval "$(pixi shell-hook -s bash --as-is --change-ps1 false)"; fi' \
    >> /home/vscode/.bashrc
