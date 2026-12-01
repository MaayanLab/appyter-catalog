PYTHON ?= python3
COMPOSE_ARGS ?=
# images are named $(DOCKER_REGISTRY)/appyter-<lowercase name>:<version> (see deploy/appyters.sh)
DOCKER_REGISTRY ?= maayanlab
export PYTHON DOCKER_REGISTRY

# Get all appyter directories
APPYTERS = $(shell find appyters -name appyter.json -exec sh -c 'realpath --relative-to=appyters $$(dirname {})' \;)
APPYTER_FILES = $(foreach appyter, $(APPYTERS), appyters/$(appyter)/appyter.json)
BUILD_APPYTERS = $(foreach appyter, $(APPYTERS), appyters/$(appyter)/.build)
PUBLISH_APPYTERS = $(foreach appyter, $(APPYTERS), appyters/$(appyter)/.publish)
DEPLOY_APPYTERS = $(foreach appyter, $(APPYTERS), appyters/$(appyter)/.deploy)
K8S_DEPLOY_APPYTERS = $(foreach appyter, $(APPYTERS), appyters/$(appyter)/.k8s-deploy)
# the catalog layer every appyter image is built with
CATALOG_LAYER = compose/catalog.Dockerfile compose/catalog_helper.py $(shell find deploy/override -type f)

s+ = $(subst \ ,+,$1)
+s = $(subst +,\ ,$1)

.SECONDEXPANSION:
compose/.build: $$(shell find $$(@D) -type f ! \( -name Dockerfile -o -name .build \) | sed 's/ /+/g')
	touch $@

# each appyter has its own Dockerfile, the catalog image (compose/catalog.Dockerfile) is built on top of it
.SECONDEXPANSION:
$(BUILD_APPYTERS): $(CATALOG_LAYER) $$(call +s,$$(shell find $$(@D) -type f ! \( -name .build -o -name .deploy -o -name .publish -o -name .k8s-deploy \) | sed 's/ /+/g'))
	deploy/appyters.sh build $(@D) && touch $@

.SECONDEXPANSION:
$(PUBLISH_APPYTERS): $$(@D)/.build
	deploy/appyters.sh push $(@D) && touch $@

# docker-compose deployment
.SECONDEXPANSION:
$(DEPLOY_APPYTERS): docker-compose.yml .env $$(@D)/.build
	docker-compose up -d appyter-$(shell basename $(shell dirname $@ | awk '{print tolower($$0)}')) && touch $@

# kubernetes deployment: charts/appyter with deploy/values/appyter.yaml (+ deploy/values/appyters/<name>.yaml)
.SECONDEXPANSION:
$(K8S_DEPLOY_APPYTERS): $$(@D)/.publish deploy/values/appyter.yaml $$(wildcard deploy/values/appyters/*.yaml) $$(shell find charts/appyter -type f)
	deploy/appyters.sh deploy $(@D) && touch $@

docker-compose.yml: compose/.build $(APPYTER_FILES)
	$(PYTHON) compose/build_compose.py $(COMPOSE_ARGS) > $@

app/public/appyters.json: compose/.build .env $(APPYTER_FILES)
	$(PYTHON) compose/build_appyters.py > $@

app/.build: app/public/appyters.json docker-compose.yml app/package.json $$(call +s,$$(shell find app/public app/src -type f | sed 's/ /+/g'))
	cd app && npm i && npm run build && cd .. && docker-compose build appyters-catalog && touch $@

app/.publish: app/.build
	docker-compose push appyters-catalog && touch $@

app/.deploy: app/.build .env
	docker-compose up -d appyters-catalog && touch $@

.build: app/.build $(BUILD_APPYTERS)
.publish: app/.publish $(PUBLISH_APPYTERS)
.deploy: app/.deploy $(DEPLOY_APPYTERS)

.env: .env.example
	test -f .env || ( echo "Warning: Using .env.example, please update .env as required" && cp .env.example .env )

.PHONY: build
build: .build

.PHONY: publish
publish: .publish

.PHONY: deploy
deploy: .deploy

# kubernetes: the platform (catalog ui, registry, orchestrator, postgres/postgrest), see docs/catalog-deployment.md
.PHONY: platform-build platform-publish platform-deploy
platform-build:
	deploy/appyters.sh platform-build
platform-publish: platform-build
	deploy/appyters.sh platform-push
platform-deploy:
	deploy/appyters.sh platform-deploy

deploy/values/appyter.yaml deploy/values/platform.yaml:
	@echo "$@ not found, create it from $(@:.yaml=.example.yaml)" >&2 && false

# kubernetes: every appyter
.PHONY: k8s-publish k8s-deploy
k8s-publish: $(PUBLISH_APPYTERS)
k8s-deploy: $(K8S_DEPLOY_APPYTERS)
