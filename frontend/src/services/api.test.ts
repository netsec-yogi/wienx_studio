import { afterEach, describe, expect, it, vi } from "vitest";
import { ApiError, api, describeError, request } from "./api";

function jsonResponse(status: number, body: unknown): Response {
  return new Response(JSON.stringify(body), { status, headers: { "Content-Type": "application/json" } });
}

function stubFetch(implementation: (url: string, init: RequestInit) => Promise<Response>) {
  const mock = vi.fn(implementation);
  vi.stubGlobal("fetch", mock);
  return mock;
}

async function failure(promise: Promise<unknown>): Promise<ApiError> {
  try {
    await promise;
  } catch (error) {
    if (error instanceof ApiError) return error;
    throw error;
  }
  throw new Error("the request was expected to fail");
}

afterEach(() => {
  vi.unstubAllGlobals();
});

describe("request over HTTP", () => {
  it("prefixes the path, sends JSON and returns the body", async () => {
    const fetchMock = stubFetch(() => Promise.resolve(jsonResponse(201, { id: "p1", name: "Si" })));
    const project = await api.createProject({ name: "Si" });
    expect(project).toMatchObject({ id: "p1" });
    const [url, init] = fetchMock.mock.calls[0] ?? [];
    expect(url).toBe("/api/v1/projects");
    expect(init?.method).toBe("POST");
    expect(init?.body).toBe(JSON.stringify({ name: "Si" }));
  });

  it("sends no body for GET and accepts a null result", async () => {
    const fetchMock = stubFetch(() => Promise.resolve(jsonResponse(200, null)));
    await expect(api.verification()).resolves.toBeNull();
    expect(fetchMock.mock.calls[0]?.[1].body).toBeUndefined();
  });

  it("turns a backend error body into a typed ApiError", async () => {
    stubFetch(() => Promise.resolve(jsonResponse(404, { error: { code: "not_found", message: "no project with id x", details: null } })));
    const error = await failure(api.project("x"));
    expect(error.code).toBe("not_found");
    expect(error.status).toBe(404);
    expect(error.message).toBe("no project with id x");
    expect(error.operation).toBe("Open the project");
    expect(error.unreachable).toBe(false);
    expect(describeError(error)).toBe("Open the project failed: no project with id x [not_found]");
  });

  it("keeps the validation report of a 422 invalid_structure error", async () => {
    const report = { valid: false, issues: [{ severity: "error", code: "overlap", message: "m", explanation: "e", sites: [0, 1] }], summary: null, sites: [] };
    stubFetch(() => Promise.resolve(jsonResponse(422, { error: { code: "invalid_structure", message: "structure has errors", details: report } })));
    const error = await failure(api.saveProjectStructure("p", { name: "s", lattice: { vectors: [[1, 0, 0], [0, 1, 0], [0, 0, 1]] }, sites: [] }));
    expect(error.code).toBe("invalid_structure");
    expect(error.details).toEqual(report);
  });

  it("reports an unreachable backend when fetch rejects", async () => {
    stubFetch(() => Promise.reject(new TypeError("Failed to fetch")));
    const error = await failure(api.health());
    expect(error.code).toBe("unreachable");
    expect(error.unreachable).toBe(true);
    expect(error.message).toContain("Failed to fetch");
  });

  it("treats a non-JSON gateway answer as unreachable and other non-JSON answers as malformed", async () => {
    stubFetch(() => Promise.resolve(new Response("<html>Bad Gateway</html>", { status: 502 })));
    expect((await failure(api.health())).code).toBe("unreachable");
    stubFetch(() => Promise.resolve(new Response("oops", { status: 500 })));
    expect((await failure(api.health())).code).toBe("malformed_response");
  });

  it("does not trust an error body with an unknown shape", async () => {
    stubFetch(() => Promise.resolve(jsonResponse(500, { message: "boom" })));
    const error = await failure(request("GET", "/features"));
    expect(error.code).toBe("malformed_response");
    expect(error.operation).toBe("GET /features");
  });

  it("escapes identifiers in paths", async () => {
    const fetchMock = stubFetch(() => Promise.resolve(jsonResponse(200, { trashed_to: "/t" })));
    await api.deleteProject("a/b c");
    expect(fetchMock.mock.calls[0]?.[0]).toBe("/api/v1/projects/a%2Fb%20c");
  });
});

describe("request through Tauri", () => {
  it("invokes api_request and unwraps { status, body }", async () => {
    const invoke = vi.fn(() => Promise.resolve({ status: 200, body: { status: "ok", version: "0.1.0", data_dir: "/d" } }));
    vi.stubGlobal("window", { __TAURI__: { core: { invoke } } });
    const fetchMock = stubFetch(() => Promise.reject(new Error("fetch must not be used")));
    await expect(api.health()).resolves.toMatchObject({ version: "0.1.0" });
    expect(invoke).toHaveBeenCalledWith("api_request", { method: "GET", path: "/system/health", body: null });
    expect(fetchMock).not.toHaveBeenCalled();
  });

  it("maps status >= 400 and invoke failures to ApiError", async () => {
    const invoke = vi.fn(() => Promise.resolve({ status: 409, body: { error: { code: "conflict", message: "name taken", details: null } } }));
    vi.stubGlobal("window", { __TAURI__: { core: { invoke } } });
    expect((await failure(api.createProject({ name: "x" }))).code).toBe("conflict");
    invoke.mockImplementation(() => Promise.reject(new Error("command not found")));
    expect((await failure(api.health())).code).toBe("unreachable");
  });
});
